import numpy as np
import pandas as pd

halo_struct = np.dtype([('ID', '<i8'), ('descID', '<i8'), 
                        ('localID', '<i4'), ('localDescID', '<i4'), 
                        ('numProg', '<i4'), ('snap', '<i4'), 
                        ('scalefact', '<f4'), ('descScalefact', '<f4'), 
                        ('pos', '<f4', (3,)), ('vel', '<f4', (3,)),
                        ('Mvir', '<f4'), ('Rvir', '<f4'), ('velDisp', '<f4'), ('velMax', '<f4'), ('halfmassRadius', '<f4'), 
                        ('spin', '<f4'), ('spinBullock', '<f4'), ('scalefactorLastMajorMerger', '<f4')])

#path = '/home/michele/Documents/PostDoc_ETHZ/Trees/analytic_trees/VSMDPL/mh8p26-12p5-res8p26-z4p5-20pdex/'
#f = open(path + 'tree_localhorizontal_0.dat')
f = open(path+'trees_z4.5_localhorizontal_0.dat')

path = '/home/michele/Documents/PostDoc_ETHZ/Trees/VSMD_resorted_trees/'

# Number of trees in the file
Nt = np.fromfile(f, count=1, dtype='int32').squeeze()
print('Number of trees in the file:', Nt)

"""
# Number of haloes in the tree
Nhalo = np.fromfile(f, count=1, dtype='int32').squeeze()
print('Number of haloes in the tree:', Nhalo)

# Get halo data
halos = np.fromfile(f, dtype=halo_struct, count=Nhalo)
#halos = halos.view((halo_struct, len(halo_struct)))

"""
print(halo_struct)
#for i_t in range(Nt):
for i_t in range(1):
    
    # Number of haloes in the tree
    Nhalo = np.fromfile(f, count=1, dtype='int32').squeeze()
    print('Number of haloes in the tree:', Nhalo)

    halos = np.fromfile(f, dtype=halo_struct, count=Nhalo)
    # Extract scalar fields, excluding the vector fields
    scalar_fields = [name for name in halos.dtype.names if name not in ('pos', 'vel')]
    df = pd.DataFrame({name: halos[name] for name in scalar_fields})

    # Add position and velocity components
    for i, axis in enumerate(('x', 'y', 'z')):
        df[f'pos_{axis}'] = halos['pos'][:, i]
        df[f'vel_{axis}'] = halos['vel'][:, i]

    print(df.head())    
    print(halos)
f.close()
