import os
import subprocess
from Bio import pairwise2
from Bio.PDB import PDBParser, PDBIO, Select
from Bio.PDB.Polypeptide import PPBuilder
from utils.request_tools import safe_request



def download_protein_pdb(pdb_id, download_path):
    if not os.path.exists(download_path):
        url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
        try:
            response = safe_request(url)
            with open(download_path , 'w') as f:
                f.write(response)
            return True
        except:
            print(f"Failed to download {pdb_id}")
            return False
        

def download_protein_cif(pdb_id, download_path):
    if not os.path.exists(download_path):
        url = f"https://files.rcsb.org/download/{pdb_id}.cif"
        try:
            response = safe_request(url)
            with open(download_path , 'w') as f:
                f.write(response)
            return True
        except:
            print(f"Failed to download {pdb_id}")
            return False


def protein_cif_to_pdb(protein_cif_file, output_pdb_file):
    if not os.path.exists(output_pdb_file):
        # obabel xxx.cif -O xxx.pdb -xr
        command = [
            'obabel',
            protein_cif_file,
            '-O', output_pdb_file,
            '-xr'
        ]
        subprocess.run(command)#, capture_output=True)


def clean_pdb(input_pdb, output_pdb):
    if os.path.exists(output_pdb):
        return
    class ProteinSelect(Select):
        def accept_residue(self, residue):
            hetfield = residue.id[0]
            # hetfield == " " 表示标准氨基酸/核苷酸
            return hetfield == " "
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("protein", input_pdb)
    io = PDBIO()
    io.set_structure(structure)
    io.save(output_pdb, ProteinSelect())


def extract_sequences_from_pdb_all_chains(pdb_path):
    """从PDB文件中提取所有链的序列及残基编号映射"""
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("prot", pdb_path)
    model = structure[0]
    ppb = PPBuilder()

    chains_info = []
    for chain in model:
        seq = ""
        residue_indices = []
        for pp in ppb.build_peptides(chain):
            seq_fragment = str(pp.get_sequence())
            seq += seq_fragment
            residue_indices += [res.id[1] for res in pp]
        if seq:  # 跳过无序链
            chains_info.append((chain.id, seq, residue_indices))
    return structure, chains_info


def find_longest_concentrated_match(seq1, seq2, gap_tolerance=7, min_match_ratio=0.8):
    """
    寻找允许短gap的集中匹配最长片段
    Seq1(参考) <- Seq2
    """
    alignments = pairwise2.align.globalxx(seq1, seq2)
    aligned1, aligned2, score, begin, end = alignments[0]
    match_line = ''.join('|' if a == b else ' ' for a, b in zip(aligned1, aligned2)) # 构造匹配标识字符串

    # 建立 aligned2 -> seq2 的位置映射
    aligned_to_seq2 = []
    seq2_counter = 0
    for a in aligned2:
        if a != '-':
            aligned_to_seq2.append(seq2_counter)
            seq2_counter += 1
        else:
            aligned_to_seq2.append(None)

    # 扫描aligned2以找到“集中匹配最长片段”
    best_score = 0
    i = 0
    n = len(match_line)
    best_indices = []

    while i < n:
        # 跳过开头的缺口
        while i < n and match_line[i] == ' ':
            i += 1
        if i >= n:
            break

        mismatch_run = 0
        matches = 0
        total = 0
        matched_indices = []
        while i < n:
            m = match_line[i]
            total += 1
            if m == '|':
                matches += 1
                matched_indices.append(i)
                mismatch_run = 0
            else:
                mismatch_run += 1

            # 如果连续不匹配超过容忍，就结束
            if mismatch_run > gap_tolerance:
                break
            i += 1

        match_ratio = matches / total if total > 0 else 0
        current_score = matches
        if match_ratio >= min_match_ratio and current_score > best_score:
            best_score = current_score
            best_indices = matched_indices.copy()
        i += 1

    aligned_region_seq2 = ''.join([aligned2[idx] for idx in best_indices])
    seq2_index_list = [aligned_to_seq2[i] for i in best_indices if aligned_to_seq2[i] is not None]  # 找出seq2中对应的残基区间
    return aligned_region_seq2, seq2_index_list, best_score


def find_concentrated_match(seq1, seq2, min_consecutive_match=15, max_gap_within=3):
    """
    在 pairwise2 的对齐结果中，寻找 seq2 的所有“集中匹配片段”
    定义：
      - 连续匹配区段之间若仅隔短gap（<= max_gap_within），仍视为一个整体片段。
      - 片段内只计入真正匹配的残基（'|'），不匹配残基跳过。
      - 若一个片段中匹配残基数 >= min_consecutive_match，则计入集中匹配。

    例：
    TRARRPESKATNATLDPRSFLLRNPNDKYEPFWEDEEKNESGLTEYRLVSINKSSPLQKQLPAFISEDASGYLTSSWLTLFVPSVYTGVFVVSLPLNIMAIVVFILKMKVKKPAVVYMLHLATADVLFVSVLPFKISYYFSGSDWQFGSELCRFVTAAFYCNMYASILLMTVISIDRFLAVVYPMQSLSWRTLGRASFTCLAIWALAIAGVVPLLLKEQTIQVPGLN-ITTCHDVLN-ETLLEGYYAYYFSAFSAVFFFVPLIISTVCYVSIIRCLSSSA-------------------------------------------------------V-----A----N-------R-------------S---------------------------------K----------KSR--------A------------------------LFLSAAVFCIFIICFGPTNVLLIAHYSFLSHTSTTEAAYFAYLLCVCVSSISCCIDPLIYYYASSECQRYVYSILCCKESSDPSSYNSSGQLMASKMDTCSSNLNNSIYKKLLT
                                                                       ||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||     ||||||||||||||||||||||||||||||||||||  ||||||||  ||||||||||||||||||||||||||||||||||||||||||                                                       |     |    |       |             |                                 |          |||        |                        ||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||| |       |     |                    |
    -------------------------------------------------------------------DASGYLTSSWLTLFVPSVYTGVFVVSLPLNIMAIVVFILKMKVKKPAVVYMLHLATADVLFVSVLPFKISYYFSGSDWQFGSELCRFVTAAFYCNMYASILLMTVISIDRFLAVVYPM-----RTLGRASFTCLAIWALAIAGVVPLLLKEQTIQVPGL-GITTCHDVL-SETLLEGYYAYYFSAFSAVFFFVPLIISTVCYVSIIRCLSSSANIFEMLRIDEGLRLKIYKNTEGYYTIGIGHLLTKSPSLNAAKSELDKAIGRNTNGVITKDEAEKLFNQDVDAAVRGILRNAKLKPVYDSLDAVRRAALINMVFQMGETGVAGFTNSLRMLQQKRWDEAAVNLAKSRWYNQTPNRAKRVITTFRTGTWDAYANRSKKSRALFLSAAVFCIFIICFGPTNVLLIAHYSFLSHTSTTEAAYFAYLLCVCVSSISCCIDPLIYYYA-S-------S-----E--------------------C--------------

    返回：
      aligned_region_seq2: 拼接所有集中匹配片段的序列
      seq2_index_list: 匹配在 seq2 中的索引（0-based）
      total_score: 所有集中匹配片段的匹配残基总数
    """
    alignments = pairwise2.align.globalxx(seq1, seq2)
    best_matched_indices_all = []
    best_score = 0

    # pairwise2多个对齐方法，选最好的
    # TODO 
    # pairwise不太好，选其他的对齐方法
    for aligned1, aligned2, score, begin, end in alignments:
        # aligned1, aligned2, score, begin, end = alignments[0]

        # 匹配标识字符串
        match_line = ''.join('|' if a == b else ' ' for a, b in zip(aligned1, aligned2))
        # print(aligned1)
        # print(match_line)
        # print(aligned2)

        # 构建 aligned2 -> seq2 的映射
        aligned_to_seq2 = []
        seq2_counter = 0
        for a in aligned2:
            if a != '-':
                aligned_to_seq2.append(seq2_counter)
                seq2_counter += 1
            else:
                aligned_to_seq2.append(None)

        matched_indices_all = []
        n = len(match_line)
        i = 0

        while i < n:
            # 跳过非匹配区直到找到一个可能的起始点
            if match_line[i] != '|':
                i += 1
                continue

            # 找到一个潜在匹配片段的开始
            segment_indices = [i]
            j = i + 1
            gap_count = 0
            while j < n:
                if match_line[j] == '|':
                    segment_indices.append(j)
                    gap_count = 0  # 重置gap计数
                else:
                    gap_count += 1
                    if gap_count > max_gap_within:
                        break  # gap太长，认为片段结束
                j += 1

            # 判断该片段是否有效（匹配残基数量超过阈值）
            match_count = sum(match_line[idx] == '|' for idx in segment_indices)
            if match_count >= min_consecutive_match:
                # 仅保留匹配位
                segment_indices = [idx for idx in segment_indices if match_line[idx] == '|']
                matched_indices_all.extend(segment_indices)

            i = j  # 跳到下一个可能片段
        matched_indices_all = sorted(set(matched_indices_all))  # 去重并排序

        if len(matched_indices_all) > len(best_matched_indices_all):
            best_matched_indices_all = matched_indices_all.copy()

    # 将对齐索引映射回 seq2 原始位置
    aligned_region_seq2 = ''.join([aligned2[idx] for idx in best_matched_indices_all])
    seq2_index_list = [aligned_to_seq2[i] for i in best_matched_indices_all if aligned_to_seq2[i] is not None]  # 找出seq2中对应的残基区间
    return aligned_region_seq2, seq2_index_list, best_score



def extract_pdb_matched_structure(pdb_path, target_sequence, out_pdb_path):
    """自动检测最优链并提取集中匹配结构"""
    structure, chains_info = extract_sequences_from_pdb_all_chains(pdb_path)

    # 遍历所有链，找出最佳匹配
    best_result = None
    for chain_id, seq, residue_indices in chains_info:
        matched_seq, indices, score = find_concentrated_match(target_sequence, seq)
        if indices is None:
            continue
        match_len = len(matched_seq)
        print(f"链 {chain_id}: 匹配长度={match_len}, 得分={score}")
        if not best_result or match_len > best_result["length"]:
            best_result = {
                "chain_id": chain_id,
                "seq": seq,
                "matched_seq": matched_seq,
                "range": indices,
                "length": match_len,
                "score": score,
                "residue_indices": residue_indices
            }
    if not best_result:
        print("❌ 未找到任何显著匹配。")
        return None

    # 根据最佳链提取结构
    chain_id = best_result["chain_id"]
    res_id_range = [best_result["residue_indices"][i] for i in best_result["range"]]
    matched_seq = best_result["matched_seq"]

    class RegionSelect(Select):
        def accept_chain(self, chain):
            return chain.id == chain_id
        def accept_residue(self, residue):
            res_id = residue.id[1]
            return res_id in res_id_range

    io = PDBIO()
    io.set_structure(structure)
    io.save(out_pdb_path, select=RegionSelect())

    print(f"\n✅ 最佳匹配链: {chain_id}")
    print(f"残基范围: {res_id_range}")
    print(f"匹配序列长度: {best_result['length']}")
    print(f"输出文件: {out_pdb_path}")
    print(f"匹配序列:\n{matched_seq}")
    return best_result



def prepare_protein_pdb(pdb_id: str, protein_name: str, sequence: str, output_dir: str) -> str:
    clean_pdb_path = f'{output_dir}/{protein_name}.pdb'
    if os.path.exists(clean_pdb_path):
        return clean_pdb_path
    
    # 下载pdb，清洗
    os.makedirs(output_dir, exist_ok=True)
    pdb_path = f'{output_dir}/{pdb_id}.pdb'
    success = download_protein_pdb(pdb_id, pdb_path)
    # pdb获取失败时，尝试获取cif
    if not success:
        cif_path = f'{output_dir}/{pdb_id}.cif'
        download_protein_cif(pdb_id, cif_path)
        protein_cif_to_pdb(cif_path, pdb_path)

    # clean_pdb(pdb_path, clean_pdb_path)
    extract_pdb_matched_structure(pdb_path, sequence, clean_pdb_path)
    return clean_pdb_path