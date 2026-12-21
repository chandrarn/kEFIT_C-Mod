"""
Read-only backup of the EFIT trees that a mistaken kinetic-EFIT run could
overwrite:
  EFIT21  - the base k-files (EFIT mode -5) inherit MDS_TREE='efit21'
  EFIT01  - run_efitkts sets MDS_TREE='efit01' in the kinetic k-files

For every node that holds data, the complete MDS+ record is saved in MDS+'s own
serialized form (record.serialize()), which preserves data, dimensions, units,
expressions and types exactly. To turn a saved blob back into the identical
record (records may reference other nodes, so a tree must be open):
    tree = MDSplus.Tree(tree_name, shot, 'ReadOnly')
    rec  = tree.tdiExecute('SerializeIn($)', MDSplus.Uint8Array(np.frombuffer(blob, np.uint8)))

The trees are opened explicitly with mode 'ReadOnly'; nothing is written to MDS+.

Output: <base>/backup/<tree>_<shot>.pkl     {fullpath: serialized bytes, ...} + metadata
        <base>/backup/<tree>_<shot>_inventory.txt   list of nodes, usage, size
Run:    kefit-backup SHOT [SHOT ...] [--base-dir DIR]   (back up if missing, then verify)
Used by the pipeline (kefit-run): ensure_backup() before any MDS+ access, check_unchanged()
at the end.
"""
import os
import pickle
import datetime
import numpy as np
import MDSplus

from . import config
from .console import info

TREES = ['efit21', 'efit01']


def backup(tree_name, shot):
    """Save every node with data of `tree_name` for `shot` (read-only). Returns the metadata,
    or None if the tree does not exist for this shot."""
    try:
        tree = MDSplus.Tree(tree_name, shot, 'ReadOnly')
    except Exception as err:
        # Only a missing pulse file (TreeFOPENR) means "this shot has no such tree". Anything
        # else (e.g. TreeNOPATH: the MDS+ tree paths are not set in this shell) means the tree
        # could not be backed up, and the run must not go on without a backup.
        if type(err).__name__ != 'TreeFOPENR':
            hint = (' The MDS+ tree paths are not set in this shell: use a login shell, or '
                    '"source /etc/profile.d/mdsplus.sh".') if type(err).__name__ == 'TreeNOPATH' else ''
            raise RuntimeError(f'cannot open the {tree_name.upper()} tree of {shot} to back it up '
                               f'({type(err).__name__}).{hint}') from err
        info(f'  {tree_name} {shot}: no pulse file ({type(err).__name__}) - nothing to back up')
        return None

    records, inventory, n_fail = {}, [], 0
    for node in tree.getNodeWild('***'):
        path = str(node.fullpath)
        try:
            length = int(node.length)
        except Exception:
            length = 0
        usage = str(node.usage)
        if length == 0:
            inventory.append(f'{path}\t{usage}\t0\t(empty)')
            continue
        try:
            rec = node.getRecord()
            records[path] = bytes(rec.serialize().data())
            inventory.append(f'{path}\t{usage}\t{length}')
        except Exception as err:
            n_fail += 1
            inventory.append(f'{path}\t{usage}\t{length}\tREAD ERROR {type(err).__name__}')

    meta = {'tree': tree_name, 'shot': shot, 'n_nodes': len(inventory),
            'n_records': len(records), 'n_read_errors': n_fail,
            'saved_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(),
            'how_to_restore_one': "tree.tdiExecute('SerializeIn($)', MDSplus.Uint8Array(np.frombuffer(blob, np.uint8)))"}
    base = os.path.join(config.BACKUP_DIR, f'{tree_name}_{shot}')
    with open(base + '.pkl.partial', 'wb') as fh:
        pickle.dump({'meta': meta, 'records': records}, fh)
    with open(base + '_inventory.txt.partial', 'w') as fh:
        fh.write('\n'.join(inventory) + '\n')
    size_mb = os.path.getsize(base + '.pkl.partial') / 1e6
    info(f'  {tree_name} {shot}: {len(inventory)} nodes, {len(records)} with data, '
         f'{n_fail} read errors -> {base}.pkl ({size_mb:.1f} MB)')
    return meta


def ensure_backup(tree_name, shot):
    """Back up the tree for this shot unless a backup already exists. The backup files are
    made read-only. Returns 'existing', 'created' or 'no tree'."""
    import fcntl
    os.makedirs(config.BACKUP_DIR, exist_ok=True)
    base = os.path.join(config.BACKUP_DIR, f'{tree_name}_{shot}')
    # one run at a time per tree/shot: a run of the same shot started meanwhile waits here until
    # the backup is complete, then uses it ('existing')
    with open(base + '.lock', 'w') as lock:
        fcntl.lockf(lock, fcntl.LOCK_EX)
        if os.path.exists(base + '.pkl'):
            return 'existing'
        if backup(tree_name, shot) is None:
            return 'no tree'
        # files were written as *.partial: make them read-only, inventory first, the .pkl last,
        # so that a .pkl only ever exists complete
        for ext in ('_inventory.txt', '.pkl'):
            os.chmod(base + ext + '.partial', 0o444)
            os.replace(base + ext + '.partial', base + ext)
    return 'created'


# ---------------------------------------------------------------------------------------------
# Temporary backups (kefit-run deletes the backups it made once its final check has passed)
# ---------------------------------------------------------------------------------------------
def _base(tree_name, shot):
    return os.path.join(config.BACKUP_DIR, f'{tree_name}_{shot}')


def register_use(tree_name, shot):
    """Mark the backup of this tree/shot as in use by this process, so that another kefit-run of
    the same shot (in parallel) does not delete it. Returns the marker path (see release_use)."""
    import socket
    os.makedirs(config.BACKUP_DIR, exist_ok=True)
    marker = f'{_base(tree_name, shot)}.inuse.{socket.gethostname()}.{os.getpid()}'
    with open(marker, 'w') as fh:
        fh.write(datetime.datetime.now().isoformat() + '\n')
    return marker


def release_use(marker):
    if os.path.exists(marker):
        os.remove(marker)


def in_use_by_others(tree_name, shot, own_marker=None):
    """True if another process has marked this backup as in use (a marker left by a run that was
    killed hard also counts, which keeps the backup: the safe side)."""
    import glob
    return any(m != own_marker for m in glob.glob(f'{_base(tree_name, shot)}.inuse.*'))


def mark_temporary(tree_name, shot, temporary=True):
    """A '.temporary' flag next to a backup means: made by kefit-run without --keep-backup, to be
    deleted by the last run of the shot to finish (after a successful check)."""
    flag = _base(tree_name, shot) + '.temporary'
    if temporary:
        open(flag, 'w').close()
    elif os.path.exists(flag):
        os.remove(flag)


def is_temporary(tree_name, shot):
    return os.path.exists(_base(tree_name, shot) + '.temporary')


def delete_backup(tree_name, shot):
    """Delete the backup files of this tree/shot (they are read-only, but the folder is not)."""
    for ext in ('.pkl', '_inventory.txt', '.temporary', '.lock'):
        if os.path.exists(_base(tree_name, shot) + ext):
            os.remove(_base(tree_name, shot) + ext)


def check_unchanged(tree_name, shot):
    """Compare the live tree with its backup. Returns a dict:
      ok        - True if every saved record is byte-identical AND no other node has gained data
      n_same, n_saved, changed (paths whose record differs or vanished), new (paths with data
      now that were empty at backup time), missing_backup (True if there is no backup)."""
    base = os.path.join(config.BACKUP_DIR, f'{tree_name}_{shot}.pkl')
    if not os.path.exists(base):
        return {'ok': True, 'missing_backup': True, 'n_same': 0, 'n_saved': 0, 'changed': [], 'new': []}
    saved = pickle.load(open(base, 'rb'))['records']
    tree = MDSplus.Tree(tree_name, shot, 'ReadOnly')
    changed, new, n_same = [], [], 0
    # 1. every saved record must serialize to exactly the same bytes now
    for path, blob in saved.items():
        try:
            live = bytes(tree.getNode(path).getRecord().serialize().data())
        except Exception:
            live = None
        if live == blob:
            n_same += 1
        else:
            changed.append(path)
    # 2. no node that was empty at backup time may hold data now (a fresh write)
    for node in tree.getNodeWild('***'):
        path = str(node.fullpath)
        try:
            has_data = int(node.length) > 0
        except Exception:
            has_data = False
        if has_data and path not in saved:
            new.append(path)
    return {'ok': not changed and not new, 'missing_backup': False, 'n_same': n_same,
            'n_saved': len(saved), 'changed': changed, 'new': new}


def verify(tree_name, shot):
    """Re-open read-only and check that EVERY saved record is byte-identical to a
    fresh serialization of the live record (records can reference other nodes,
    e.g. a time axis, so comparing serialized bytes is the exact test)."""
    base = os.path.join(config.BACKUP_DIR, f'{tree_name}_{shot}.pkl')
    if not os.path.exists(base):
        return
    saved = pickle.load(open(base, 'rb'))['records']
    tree = MDSplus.Tree(tree_name, shot, 'ReadOnly')
    res = check_unchanged(tree_name, shot)
    print(f'    verify: {res["n_same"]}/{res["n_saved"]} records byte-identical to the live tree; '
          f'{len(res["new"])} nodes with new data')
    # and show that the main signals deserialize to the expected shapes
    for tag in ['\\efit_aeqdsk:cpasma', '\\efit_geqdsk:psirz', '\\efit_geqdsk:qpsi']:
        try:
            path = str(tree.getNode(tag).fullpath)
        except Exception:
            continue
        blob = MDSplus.Uint8Array(np.frombuffer(saved[path], dtype=np.uint8))
        rec = tree.tdiExecute('SerializeIn($)', blob)
        same = np.array_equal(np.asarray(rec.data()), np.asarray(tree.getNode(path).data()))
        print(f'    restored {tag:22s} {np.asarray(rec.data()).shape} equal to live data: {same}')


def main():
    import argparse
    ap = argparse.ArgumentParser(description='Back up (read-only) the EFIT21 and EFIT01 trees of the '
                                             'given shots if not yet backed up, then verify them. '
                                             'These backups are permanent: kefit-run never deletes them.')
    ap.add_argument('shots', type=int, nargs='+')
    ap.add_argument('--base-dir', help='folder for backup/ (default: $KEFIT_BASE_DIR or the current directory)')
    args = ap.parse_args()
    config.set_base_dir(args.base_dir)
    for shot in args.shots:
        for tree_name in TREES:
            print(f'  {tree_name} {shot}: backup {ensure_backup(tree_name, shot)}')
            mark_temporary(tree_name, shot, False)   # made permanent, even if a kefit-run made it
            verify(tree_name, shot)


if __name__ == '__main__':
    main()
