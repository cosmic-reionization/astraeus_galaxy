import numpy as np
import pandas as pd
import h5py

halo_struct = np.dtype([('ID', '<i8'), ('descID', '<i8'), 
                        ('localID', '<i4'), ('localDescID', '<i4'), 
                        ('numProg', '<i4'), ('snap', '<i4'), 
                        ('scalefact', '<f4'), ('descScalefact', '<f4'), 
                        ('pos', '<f4', (3,)), ('vel', '<f4', (3,)),
                        ('Mvir', '<f4'), ('Rvir', '<f4'), ('velDisp', '<f4'), 
                        ('velMax', '<f4'), ('halfmassRadius', '<f4'), 
                        ('spin', '<f4'), ('spinBullock', '<f4'), ('scalefactorLastMajorMerger', '<f4')])

#path = '/home/michele/Documents/PostDoc_ETHZ/Trees/analytic_trees/VSMDPL/mh8p26-12p5-res8p26-z4p5-20pdex/'
#input_fiel = 'tree_localhorizontal_0.dat'

path = '/home/michele/Documents/PostDoc_ETHZ/Trees/VSMD_resorted_trees/'
input_file = 'trees_z4.5_localhorizontal_0.dat'

f = open(path+input_file)
# Number of trees in the file
Nt = np.fromfile(f, count=1, dtype='int32').squeeze()
f.close()

print('Number of trees in the file:', Nt)

output_file = path+input_file.replace('.dat', '.h5')

# Scalar properties
scalar_fields = [name for name in halo_struct.names if name not in ('pos', 'vel')]

with h5py.File(output_file, 'w') as hf:

    # Store tree offsets
    offsets = hf.create_dataset('tree_offsets', shape=(Nt + 1,), dtype='int64')

    offsets[0] = 0

    # Create extendible datasets
    halos_group = hf.create_group('halos')

    for name in scalar_fields:
        dtype = halo_struct.fields[name][0]
        halos_group.create_dataset(name, shape=(0,), maxshape=(None,), dtype=dtype, chunks=True, compression='gzip')

    # Position and velocity
    for name in ('pos', 'vel'):

        dtype = halo_struct.fields[name][0]

        halos_group.create_dataset(name, shape=(0, 3), maxshape=(None, 3), dtype=dtype, chunks=True, compression='gzip')

with open(path + input_file, 'rb') as f:
    with h5py.File(output_file, 'a') as hf:

        Nt = np.fromfile(f, count=1, dtype='int32')[0]

        halos_group = hf['halos']
        offsets = hf['tree_offsets']

        total_halos = 0

        for i_t in range(Nt):
            # Number of haloes
            Nhalo = np.fromfile(f, count=1, dtype='int32')[0]

            # Read halo data
            halos = np.fromfile(f, dtype=halo_struct, count=Nhalo)

            # Append scalar properties
            for name in scalar_fields:

                ds = halos_group[name]

                ds.resize(total_halos + Nhalo, axis=0)
                ds[total_halos:] = halos[name]

            # Append vector properties
            for name in ('pos', 'vel'):

                ds = halos_group[name]

                ds.resize(total_halos + Nhalo, axis=0)
                ds[total_halos:] = halos[name]

            # Update offsets
            total_halos += Nhalo
            offsets[i_t + 1] = total_halos

            if i_t % 100 == 0:
                print(f'Processed tree {i_t}/{Nt}')

print('Total number of haloes:', total_halos)


with h5py.File(output_file, 'r') as hf:
    i_t = 10

    start = hf['tree_offsets'][i_t]
    end = hf['tree_offsets'][i_t + 1]

    halos_group = hf['halos']

    data = {name: halos_group[name][start:end] for name in halos_group}

    df = pd.DataFrame(data)

    print(df.head())
