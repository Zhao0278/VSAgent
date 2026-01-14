import requests
import time
from Bio import Entrez


def safe_request_short(url, params=None, headers=None, timeout=60, return_ori_r=False):
    """Perform a HTTP GET with basic retry/backoff and return text or raise."""
    MAX_RETRIES = 3
    for attempt in range(MAX_RETRIES):
        try:
            r = requests.get(url, params=params, headers=headers, timeout=timeout)
            r.raise_for_status()
            if return_ori_r:
                return r
            else:
                return r.text
        except Exception as exc:
            wait = 2 ** attempt
            print(f"Request error (attempt {attempt+1}): {exc}. Retrying in {wait}s...")
            time.sleep(wait)
    raise RuntimeError(f"Failed to GET {url} after retries.")



def safe_request(url, params=None, headers=None, timeout=60, return_ori_r=False):
    """Keep trying the request until success or total wait time exceeds 30 minutes."""
    MAX_TOTAL_WAIT = 1800  # 30 minutes
    attempt = 0
    total_wait = 0

    while True:
        try:
            r = requests.get(url, params=params, headers=headers, timeout=timeout)
            r.raise_for_status()
            return r if return_ori_r else r.text

        except Exception as exc:
            # Calculate backoff time
            backoff = min(2 ** attempt, 60)  # cap each wait at 60s
            attempt += 1
            # Check if waiting further exceeds the limit
            if total_wait + backoff > MAX_TOTAL_WAIT:
                raise RuntimeError(
                    f"Failed to GET {url} after {total_wait} seconds of retries. "
                    f"Last error: {exc}"
                )
            print(
                f"[safe_request] Error on attempt {attempt}: {exc}. "
                f"Retrying in {backoff}s..."
            )
            time.sleep(backoff)
            total_wait += backoff


def safe_fetch(handle_func, *args, **kwargs):
    for i in range(3):  # 最多重试 3 次
        try:
            return handle_func(*args, **kwargs)
        except Exception as e:
            print(f"连接失败，正在进行第 {i+1} 次重试... 错误: {e}")
            time.sleep(2 * (i + 1))  # 逐渐增加等待时间（退避算法）
    raise Exception("多次重试后依然无法连接 NCBI")