import common
import tifffile
import numpy as np
import argparse

parser = argparse.ArgumentParser()

def len4(s):
        if len(s) != 4:
                raise Exception("sample/exp/meas should have lenth 4")
        return s

parser.add_argument("--sample", type=len4)
parser.add_argument("--exp",    type=len4)
parser.add_argument("--meas",   type=len4)
args = parser.parse_args()

if int(args.sample) >= 50:
    basepath = '/data2/acarter/faxtor2/'
else:
    basepath = '/data/acarter/faxtor2/'

dir = f"{basepath}SAMPLE_{args.sample}/EXPERIMENT_{args.exp}/MEASUREMENT_{args.meas}/PCO_EDGE/"

path = f"{dir}corrected_data.tiff"

s = f'{args.sample}_{args.exp}_{args.meas}'
properties = {
      '0002_0002_0002': dict(time_step = 0.1, particle_diameter = 7.75),
      
      '0004_0000_0001': dict(time_step = 0.2, particle_diameter = 7.75),
      '0004_0000_0002': dict(time_step = 0.2, particle_diameter = 7.75),
      
      '0007_0000_0003': dict(time_step = 0.2, particle_diameter = 7.75),
      '0007_0000_0004': dict(time_step = 0.2, particle_diameter = 7.75),
      
      '0009_0000_0003': dict(time_step = 0.2, particle_diameter = 9.2),
      '0009_0000_0005': dict(time_step = 0.2, particle_diameter = 9.2),
      
      '0010_0000_0001': dict(time_step = 0.2, particle_diameter = 7.75),
      '0010_0000_0002': dict(time_step = 0.2, particle_diameter = 7.75),
      
      '0011_0000_0008': dict(time_step = 0.2, particle_diameter = 9.2),
      '0011_0000_0009': dict(time_step = 0.2, particle_diameter = 9.2),

      '0013_0000_0002': dict(time_step = 0.5, particle_diameter = 4),

      '0015_0000_0001': dict(time_step = 0.4, particle_diameter = 4),
      '0015_0000_0002': dict(time_step = 0.4, particle_diameter = 4),
      '0015_0000_0003': dict(time_step = 0.5, particle_diameter = 4),
      
      '0017_0000_0002': dict(time_step = 0.5, particle_diameter = 4),
      '0017_0000_0003': dict(time_step = 0.5, particle_diameter = 4),
      
      '0020_0000_0005': dict(time_step = 0.2, particle_diameter = 4),
      '0020_0000_0006': dict(time_step = 0.2, particle_diameter = 4),

      '0022_0002_0006': dict(time_step = 0.2, particle_diameter = 7.75),

      '0023_0000_0002': dict(time_step = 0.2, particle_diameter = 9.2),
      
      '0028_0000_0003': dict(time_step = 0.5, particle_diameter = 4),
      '0028_0000_0004': dict(time_step = 0.5, particle_diameter = 4),
      '0028_0000_0005': dict(time_step = 0.2, particle_diameter = 4),

      '0029_0000_0001': dict(time_step = 0.1, particle_diameter = 7.75),
      '0029_0000_0002': dict(time_step = 0.1, particle_diameter = 7.75),
      '0029_0000_0003': dict(time_step = 0.2, particle_diameter = 7.75),
      '0029_0000_0004': dict(time_step = 0.2, particle_diameter = 7.75),

      '0031_0000_0001': dict(time_step = 0.1, particle_diameter = 7.75),
      '0031_0000_0002': dict(time_step = 0.1, particle_diameter = 7.75),

      '0032_0000_0003': dict(time_step = 0.1, particle_diameter = 7.75),

      '0033_0000_0006': dict(time_step = 0.1, particle_diameter = 7.75), # time step assumed from 33.0.4

      '0034_0000_0001': dict(time_step = 0.1, particle_diameter = 9.2),
      
      '0036_0000_0003': dict(time_step = 0.1, particle_diameter = 9.2),
      '0036_0000_0004': dict(time_step = 0.1, particle_diameter = 9.2),
      
      '0038_0000_0001': dict(time_step = 0.1, particle_diameter = 4),
      '0038_0000_0002': dict(time_step = 0.1, particle_diameter = 4),
      
      '0043_0000_0001': dict(time_step = 0.1, particle_diameter = 4),
      '0043_0000_0002': dict(time_step = 0.1, particle_diameter = 4),
      
      '0044_0000_0002': dict(time_step = 0.1, particle_diameter = 9.2),
      '0044_0000_0004': dict(time_step = 0.1, particle_diameter = 9.2),
      
      '0045_0000_0001': dict(time_step = 0.1, particle_diameter = 7.75),
      '0045_0000_0002': dict(time_step = 0.1, particle_diameter = 7.75),
      '0045_0000_0003': dict(time_step = 0.1, particle_diameter = 7.75),
      '0045_0000_0004': dict(time_step = 0.1, particle_diameter = 7.75),
      
      '0047_0000_0003': dict(time_step = 0.1, particle_diameter = 7.75),
      '0047_0000_0004': dict(time_step = 0.1, particle_diameter = 7.75),

      '0053_0000_0002': dict(time_step = 0.1,  particle_diameter = 4),
      '0053_0000_0003': dict(time_step = 0.1,  particle_diameter = 4),
      '0053_0000_0004': dict(time_step = 0.15, particle_diameter = 4),
      '0053_0000_0005': dict(time_step = 0.15, particle_diameter = 4),
      '0053_0000_0006': dict(time_step = 0.15, particle_diameter = 4),

      '0054_0000_0001': dict(time_step = 0.1, particle_diameter = 7.75),
      '0054_0000_0002': dict(time_step = 0.1, particle_diameter = 7.75),
      '0054_0000_0003': dict(time_step = 0.1, particle_diameter = 7.75),
      
      '0056_0000_0001': dict(time_step = 0.1, particle_diameter = 9.2),
      '0056_0000_0002': dict(time_step = 0.1, particle_diameter = 9.2),
      '0056_0000_0003': dict(time_step = 0.1, particle_diameter = 9.2),
      '0056_0000_0004': dict(time_step = 0.1, particle_diameter = 9.2),
      '0056_0000_0005': dict(time_step = 0.1, particle_diameter = 9.2),
}
assert s in properties, f"properties for {s} not found"

print('loading', path)
stack = tifffile.imread(path)
print('loaded')

stack = np.swapaxes(stack, 2, 1)



particle_diameters = {}
common.save_data(f"preprocessing/data/stack_faxtor2_{args.sample}_{args.exp}_{args.meas}.npz",
                 stack=stack, pixel_size=0.65, **properties[s])
