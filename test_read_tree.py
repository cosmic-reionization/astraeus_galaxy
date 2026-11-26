import numpy as np
import pandas as pd

path = '/home/michele/Documents/PostDoc_ETHZ/Trees/analytic_trees/VSMDPL/mh8p26-12p5-res8p26-z4p5-20pdex/'
filename = path + 'tree_localhorizontal_0.dat'

halo_struct = np.dtype([
    ('ID', '<i8'), ('descID', '<i8'),
    ('localID', '<i4'), ('localDescID', '<i4'),
    ('numProg', '<i4'), ('snap', '<i4'),
    ('scalefact', '<f4'), ('descScalefact', '<f4'),
    ('pos', '<f4', (3,)), ('vel', '<f4', (3,)),
    ('Mvir', '<f4'), ('Rvir', '<f4'),
    ('velDisp', '<f4'), ('velMax', '<f4'),
    ('halfmassRadius', '<f4'), ('spin', '<f4'),
    ('spinBullock', '<f4'),
    ('scalefactorLastMajorMerger', '<f4')
])

scalar_fields = [
    name for name in halo_struct.names
    if name not in ('pos', 'vel')
]

with open(filename, 'rb') as f:
    Nt = int(np.fromfile(f, dtype=np.int32, count=1)[0])
    print(f'Number of trees in the file: {Nt}')

    # Read the first four trees
    for i_t in range(min(4, Nt)):
        Nhalo = int(np.fromfile(f, dtype=np.int32, count=1)[0])
        print(f'Tree {i_t}: {Nhalo} haloes')

        halos = np.fromfile(f, dtype=halo_struct, count=Nhalo)

        if len(halos) != Nhalo:
            raise EOFError(f'Incomplete halo data in tree {i_t}')

        # Create DataFrame from scalar fields
        df = pd.DataFrame({name: halos[name] for name in scalar_fields})

        # Expand position and velocity into individual columns
        for i, axis in enumerate(('x', 'y', 'z')):
            df[f'pos_{axis}'] = halos['pos'][:, i]
            df[f'vel_{axis}'] = halos['vel'][:, i]

        print(df.head())

        # Optional: save each tree separately
        # df.to_csv(f'tree_{i_t}.csv', index=False)
