import mmap

import h5py
import numpy as np
import pandas as pd

"""
Fast I/O for ASTRAEUS "localhorizontal" binary merger-tree files.

Binary layout (see src/halo_tree.h in astraeus):
    int32 Ntrees
    repeat Ntrees times:
        int32 Nhalos
        halo_t[Nhalos]        (96 bytes each, no padding)

Usage
-----
    import tree_io

    # one-off conversion (streams the file, low memory)
    tree_io.binary_to_hdf5('trees_..._0.dat', 'trees_..._0.h5')

    # load everything (or a subset of trees / columns) as a DataFrame
    df = tree_io.read_hdf5('trees_..._0.h5')                 # all trees
    df = tree_io.read_hdf5('trees_..._0.h5', trees=[3, 10])  # only some trees
    df.loc[(i, j), :]            # halo j (localID) of tree i -> Series
    df.loc[(i, j), 'Mvir']       # single property
    df.loc[i]                    # whole tree i

    # or skip HDF5 and read the binary directly
    df = tree_io.read_binary('trees_..._0.dat', trees=range(100))
"""

HALO_DTYPE = np.dtype([
    ('ID', '<i8'), ('descID', '<i8'),
    ('localID', '<i4'), ('localDescID', '<i4'),
    ('numProg', '<i4'), ('snap', '<i4'),
    ('scalefact', '<f4'), ('descScalefact', '<f4'),
    ('pos', '<f4', (3,)), ('vel', '<f4', (3,)),
    ('Mvir', '<f4'), ('Rvir', '<f4'),
    ('velDisp', '<f4'), ('velMax', '<f4'),
    ('halfmassRadius', '<f4'), ('spin', '<f4'),
    ('spinBullock', '<f4'),
    ('scalefactorLastMajorMerger', '<f4'),
])
assert HALO_DTYPE.itemsize == 96, 'halo_t size mismatch with halo_tree.h'

# flat column names: pos/vel are split into x, y, z components
COLUMNS = []
for _name in HALO_DTYPE.names:
    if HALO_DTYPE[_name].shape:
        COLUMNS += [f'{_name}_{ax}' for ax in 'xyz']
    else:
        COLUMNS.append(_name)


def _column_dtype(col):
    base = col[:-2] if col[:-2] in ('pos', 'vel') else col
    return HALO_DTYPE[base].base


def _flatten(halos, columns=None):
    """Structured halo array -> dict of 1D arrays with flat column names."""
    out = {}
    for name in HALO_DTYPE.names:
        if HALO_DTYPE[name].shape:
            for k, ax in enumerate('xyz'):
                col = f'{name}_{ax}'
                if columns is None or col in columns:
                    out[col] = halos[name][:, k]
        elif columns is None or name in columns:
            out[name] = halos[name]
    return out


# --------------------------------------------------------------------------
# Binary file
# --------------------------------------------------------------------------
def scan_binary(mm):
    """
    Walk the tree headers of a binary file (bytes-like / mmap).

    Returns
    -------
    nhalos : int64 array (Ntrees,)   number of halos per tree
    starts : int64 array (Ntrees,)   byte offset of the first halo of each tree
    """
    rec = HALO_DTYPE.itemsize
    ntrees = int(np.frombuffer(mm, dtype='<i4', count=1, offset=0)[0])
    nhalos = np.empty(ntrees, dtype=np.int64)
    starts = np.empty(ntrees, dtype=np.int64)
    pos = 4
    size = len(mm)
    for i in range(ntrees):
        n = int.from_bytes(mm[pos:pos + 4], 'little', signed=True)
        nhalos[i] = n
        starts[i] = pos + 4
        pos += 4 + n * rec
        if pos > size:
            raise EOFError(f'File truncated inside tree {i}')
    if pos != size:
        print(f'Warning: {size - pos} trailing bytes after last tree')
    return nhalos, starts


def _gather(mm, nhalos, starts, tree_ids):
    """Concatenate the halo records of the given trees into one array."""
    parts = [np.frombuffer(mm, dtype=HALO_DTYPE, count=nhalos[t], offset=starts[t]) for t in tree_ids]
    if not parts:
        return np.empty(0, dtype=HALO_DTYPE)
    return np.concatenate(parts)


def _make_index(tree_ids, nhalos_sel, local_id):
    tree = np.repeat(np.asarray(tree_ids, dtype=np.int64), nhalos_sel)
    return pd.MultiIndex.from_arrays([tree, local_id], names=['tree', 'halo'])


def read_binary(filename, trees=None, columns=None):
    """
    Read a binary tree file directly into a DataFrame indexed by (tree, halo),
    where `halo` is the halo's localID within its tree.
    """
    with open(filename, 'rb') as f, mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) as mm:
        nhalos, starts = scan_binary(mm)
        tree_ids = np.arange(len(nhalos)) if trees is None else np.atleast_1d(trees)
        halos = _gather(mm, nhalos, starts, tree_ids)
        data = _flatten(halos, columns)     # copies out of the mmap
        index = _make_index(tree_ids, nhalos[tree_ids], halos['localID'].copy())
        del halos
    return pd.DataFrame(data, index=index)


def binary_to_hdf5(binfile, h5file, batch_halos=5_000_000, compression=None):
    """
    Convert a binary tree file to HDF5.

    HDF5 layout:
        /tree_offsets   int64 (Ntrees+1,)  halos of tree i are rows tree_offsets[i]:tree_offsets[i+1]
        /halos/<col>    one 1D dataset per column (pos/vel split in x,y,z)

    compression: None (fastest to read), 'lzf' (fast) or 'gzip' (smallest).
    """
    with open(binfile, 'rb') as f, mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) as mm:
        nhalos, starts = scan_binary(mm)
        ntrees = len(nhalos)
        offsets = np.zeros(ntrees + 1, dtype=np.int64)
        np.cumsum(nhalos, out=offsets[1:])
        ntot = int(offsets[-1])
        print(f'{binfile}: {ntrees} trees, {ntot} halos')

        with h5py.File(h5file, 'w') as hf:
            hf.attrs['source_file'] = str(binfile)
            hf.attrs['n_trees'] = ntrees
            hf.attrs['n_halos'] = ntot
            hf.create_dataset('tree_offsets', data=offsets)
            grp = hf.create_group('halos')
            kw = dict(compression=compression)
            if compression is not None:
                kw['chunks'] = (min(max(ntot, 1), 1 << 18),)
            dsets = {c: grp.create_dataset(c, shape=(ntot,), dtype=_column_dtype(c), **kw) for c in COLUMNS}

            # write in batches of whole trees, ~batch_halos rows at a time
            t0 = 0
            while t0 < ntrees:
                t1 = int(np.searchsorted(offsets, offsets[t0] + batch_halos, side='right'))
                t1 = min(max(t1 - 1, t0 + 1), ntrees)
                halos = _gather(mm, nhalos, starts, range(t0, t1))
                r0, r1 = offsets[t0], offsets[t1]
                for c, arr in _flatten(halos).items():
                    dsets[c][r0:r1] = arr
                del halos
                print(f'  trees {t0}-{t1 - 1} written ({r1}/{ntot} halos)')
                t0 = t1
    return h5file


# --------------------------------------------------------------------------
# HDF5 file
# --------------------------------------------------------------------------
def read_hdf5(h5file, trees=None, columns=None):
    """
    Load an HDF5 tree file (written by binary_to_hdf5) into a DataFrame
    indexed by (tree, halo), where `halo` is the localID within the tree.

    trees   : None (all), an int, or a list/array of tree indices
    columns : None (all) or a list of column names (see tree_io.COLUMNS)
    """
    with h5py.File(h5file, 'r') as hf:
        offsets = hf['tree_offsets'][:]
        grp = hf['halos']
        cols = COLUMNS if columns is None else list(columns)
        need = cols if 'localID' in cols else cols + ['localID']

        if trees is None:
            tree_ids = np.arange(len(offsets) - 1)
            data = {c: grp[c][:] for c in need}
        else:
            tree_ids = np.atleast_1d(trees).astype(np.int64)
            sl = [slice(offsets[t], offsets[t + 1]) for t in tree_ids]
            data = {c: np.concatenate([grp[c][s] for s in sl]) for c in need}

    nh = offsets[tree_ids + 1] - offsets[tree_ids]
    index = _make_index(tree_ids, nh, data['localID'])
    if 'localID' not in cols:
        data.pop('localID')
    return pd.DataFrame({c: data[c] for c in cols}, index=index)


def get_halo(df, tree, halo):
    """Properties of halo `halo` (localID) in tree `tree` as a Series."""
    return df.loc[(tree, halo), :]


if __name__ == '__main__':
    import argparse
    p = argparse.ArgumentParser(description='Convert ASTRAEUS binary trees to HDF5')
    p.add_argument('binfile')
    p.add_argument('h5file', nargs='?')
    p.add_argument('--compression', default=None, choices=[None, 'lzf', 'gzip'])
    a = p.parse_args()
    out = a.h5file or a.binfile.rsplit('.dat', 1)[0] + '.h5'
    binary_to_hdf5(a.binfile, out, compression=a.compression)
