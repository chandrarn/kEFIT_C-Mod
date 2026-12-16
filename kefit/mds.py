"""Read-only MDS+ access helper."""
import time

import MDSplus

SERVER = 'alcdata'


def connect(server=SERVER, tries=5, wait=10.0):
    """MDSplus.Connection to the C-Mod data server, retried a few times: a connection can be
    refused briefly when several sessions (e.g. parallel IDL k-file jobs) connect at once."""
    for i in range(tries):
        try:
            return MDSplus.Connection(server)
        except Exception:
            if i == tries - 1:
                raise
            time.sleep(wait)
