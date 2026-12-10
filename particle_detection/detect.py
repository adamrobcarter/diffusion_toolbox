import common
import numpy as np
import time
import warnings
import trackpy
import matplotlib.pyplot as plt
import tqdm

NO_MINMASS = False

if __name__ == '__main__':
    if NO_MINMASS:
        print('warning, running with no minmass')

    for file in common.files_from_argv('preprocessing/data/', 'stack_'):
        data = common.load(f'preprocessing/data/stack_{file}.npz')
        stack             = data['stack']
        pixel_size        = data['pixel_size']
        particle_diameter = data.get('particle_diameter')
        time_step         = data.get('time_step')
        depth_of_field    = data.get('depth_of_field')
        num_timesteps = stack.shape[0]

        if num_timesteps > 1:
            stack = stack - stack.mean(axis=0)
        print('stack dtype', stack.dtype)

        print('converting stack range')
        print(f'stack min {stack.min():.3g}, mean {stack.mean():.3g}, max {stack.max():.3g}')
        stack = np.interp(stack, (stack.min(), stack.max()), (0, 1)).astype(np.float32) # f16 not supported by trackpy
        # convert to 0->1 range. the trackpy docs say so
        # print(stack.max(), stack.mean(), 'maxmean', stack.min(), stack.std())

        print('stack dtype', stack.dtype)

        threshold = 1/255
        maxsize = None
        minmass = 0
        diameter = None
        separation = None # min separation between features. default diameter + 1
        invert = False
        percentile = None # "Features must have a peak brighter than pixels in this percentile. This helps eliminate spurious peaks. default 64
        maxmass = None

        if file.startswith("faxtor2"):
            invert=True
            if (file.startswith("faxtor2_0011_0000_0006") or file.startswith("faxtor2_0011_0000_0007") or file.startswith("faxtor2_0011_0000_0008") or file.startswith("faxtor2_0011_0000_0009")
                 or file.startswith("faxtor2_0011_0000_0010") or file.startswith("faxtor2_0009")):
                 # 9um Si in PMMA
                 diameter=17
                 minmass=1
            elif file.startswith("faxtor2_0023_0000_0002") or file.startswith("faxtor2_0033_0000_0006"):
                 # 9um Si in bulk
                 diameter=17
                 minmass=2
            elif (file.startswith("faxtor2_0034")):
                 # 9um Si in Si
                 assert "rolling" in file
                 diameter=17
                 minmass=0.6
            elif (file.startswith("faxtor2_0036") or file.startswith("faxtor2_0044")):
                 # 9um Si in Si
                 assert "rolling" in file
                 diameter=17
                 minmass=0.4
            elif (file.startswith("faxtor2_0056")):
                 # 9um Si in Si
                 assert "rolling" in file
                 diameter=17
                 minmass=0.3
            elif file.startswith("faxtor2_0032"):
                 # 9um Si in Si
                 diameter=17
                 minmass=0.2

            elif (file.startswith("faxtor2_0010_0000_") or file.startswith("faxtor2_0007") or file.startswith("faxtor2_0002_0002_0002")
                 or file.startswith("faxtor2_0004") or file.startswith("faxtor2_0047")):
                 # 7um Si in PMMA
                 if file.startswith("faxtor2_0002_0002_0002"):
                     minmass=0.8
                 else:
                     minmass=1
                 diameter=15
            elif (file.startswith("faxtor2_0022_0002_0006") or file.startswith("faxtor2_0031") or file.startswith("faxtor2_0029")
                 or file.startswith("faxtor2_0045_0001")):
                 # Si 7um in bulk
                 diameter=15
                 minmass=0.8
            elif (file.startswith("faxtor2_0032") or file.startswith("faxtor2_0045")):
                 # Si 7um in Si
                 diameter=15
                 minmass=0.2
            elif (file.startswith("faxtor2_0054")):
                 # Si 7um in Si
                 diameter=15
                 minmass=0.05

            elif file.startswith("faxtor2_0020_0000_0005"):
                 # 4um Si in PMMA
                 diameter=9
                 minmass=0.2
            elif file.startswith("faxtor2_0013_0000_0002"):
                 # 4um bulk
                 diameter=9
                 minmass=0.2
            elif (file.startswith("faxtor2_0020_0000_0006") or file.startswith("faxtor2_0017") or file.startswith("faxtor2_0015")
                 or file.startswith("faxtor2_0028") or file.startswith("faxtor2_0037")):
                 # 4um Si in PMMA
                 diameter=9
                 minmass=0.3
            elif (file.startswith("faxtor2_0038")):
                 # 4um Si in Si
                 # was 0.2?, 0.5 too high, 0.2 too high
                 diameter=9
                 minmass=0.1
            elif (file.startswith("faxtor2_0043")):
                 # 4um Si in Si
                 diameter=9
                 minmass=0.005 # maybe last try
            elif file.startswith("faxtor2_0053"):
                 # 4um Si in Si
                 diameter=9
                 minmass=0.05
            elif file.startswith("faxtor2_0021"):
                 # 1.7mm in PMMA
                 diameter=7
                 minmass=0.05

            elif file.startswith("faxtor2_0060"):
                 # PS
                 diameter = 17
                 minmass = 0.5

        elif file == 'pierre_simdownsampled':
            pass
        elif file == 'pierre_sim':
            pass
        elif file == 'pierre_exp': 
            diameter = 7
            minmass = 0.2
            separation = 5
            # would threshold be good here, as it's meant to be for when the bkg is noisy?
        elif file == 'eleanor0.34' or file == 'eleanor0.01':
            diameter = 7
            minmass = 1
            
        elif file == 'eleanor0.34' or file == 'eleanor0.01' or file == 'eleanor0.34_ds1' or file == 'eleanor0.01_ds1':
            diameter = 7
            minmass = 1
            
        elif file == 'eleanor0.34_ds2' or file == 'eleanor0.01_ds2':
            diameter = 5
            minmass = 1/2
            
        elif file == 'eleanor0.34_ds4' or file == 'eleanor0.01_ds4':
            diameter = 3
            minmass = 0.01
            separation = 2.8
            
        elif file == 'eleanor0.34_ds8' or file == 'eleanor0.01_ds8':
            diameter = 3
            minmass = 0.0001
            separation = 2.8
            percentile = 20

        elif file.startswith('marine2'):
            diameter = 5
            minmass = 0.01

        elif file.startswith('marine3'):
            diameter = 9
            minmass = 0.0001
            percentile = 20

        elif file.startswith('marine'):
            # for marine10 at least
            diameter = 5
            minmass = 0.2

        elif file == 'victor0':
            diameter = 15
            minmass = 2.8
            invert = True
            threshold *= 10

        elif file == 'carlos01':
            diameter = 7
            # minmass = 2.8
            # invert = Tru
            # threshold *= 10

        elif file == 'sophie1':
            diameter = 3
            minmass = 0.015
            # invert = Tru
            threshold /= 4
            # maxmass = 0.04
            separation = 10

        elif file.startswith('faxtor006a'):
            diameter = 7
            minmass = 0.4
            invert = True
            # threshold *= 10

        elif file == 'carlos02':
            diameter = 9
            separation = 8

        else:
            raise Exception('you need to provide parameters for this dataset')


        if NO_MINMASS:
            minmass = 0

        outfile = f'{file}_nominmass' if NO_MINMASS else file

        t0 = time.time()

        print(f'starting detector, minmass={minmass}')

        assert diameter is not None, "you haven't yet provided `diameter`"
        if percentile:
            warnings.warn('percentile is not yet passed, so it is being ignored')

        # features = trackpy.batch(stack[:100], 11, processes=16)
        trackpy.quiet() # turns off reporting every frame as it's processed
        progress = tqdm.tqdm(total=stack.shape[0])
        def update(frame, features):
            progress.update()
            return features
        features = trackpy.batch(stack, processes=16, diameter=diameter, minmass=minmass,
                                separation=separation, threshold=threshold, invert=invert,
                                after_locate=update)
        progress.close()

        if maxmass:
            features = features[features['mass'] < maxmass]

        print(features.describe())

        print('mass:')
        common.term_hist(features['mass'])




        # hist_fig, hist_ax = plt.subplots(1, 1, figsize=(3, 3))
        # hist_ax.hist(features['mass'], bins=np.linspace(0, np.max(features['mass']), 20))
        # hist_ax.set_yticks([])
        # hist_ax.set_xlabel('mass')
        # hist_ax.set_ylabel('count')
        # common.save_fig(hist_fig, f'/home/acarter/presentations/cin_first/figures/mass_hist_{outfile}.png', hide_metadata=True)
        # common.save_fig(hist_fig, f'particle_detection/figures_png/mass_hist_{outfile}.png')

        # detector = stracking.detectors.DoGDetector(min_sigma=min_sigma, max_sigma=max_sigma, threshold=threshold)
        # detector_output = detector.run(stack)

        print(f'detector finished in {time.time()-t0:.0f}s')

        particles = features[['y', 'x', 'frame']].to_numpy()
        #                      ^    ^   I am aware these are the wrong way round
        # but it has to be so to work. possibly we introduced this error in the sparticles
        # tracking, but now we have to be consistant
        # ANOTHER SWAP

        # there is still a switch here which is annoying
        # is this connected to needing the right orientation for faxtor?
        # it would be really good to properly fix this

        if file == 'sophie1':
            pixel_dist_around_particle = 20
            print('stack mean', stack.mean())
            intensity_around_threshold = 0.5

            keep_rows = np.full(particles.shape[0], False, dtype=bool)

            for row_i in tqdm.trange(particles.shape[0], desc='filtering basec on intensity around particle'):
                x = int(round(particles[row_i, 0]))
                y = int(round(particles[row_i, 1]))
                pixels_around_particle = stack[max(x-pixel_dist_around_particle, 0):min(x+pixel_dist_around_particle, stack.shape[0]),
                                            max(y-pixel_dist_around_particle, 0):min(y+pixel_dist_around_particle, stack.shape[1])]
                mean_intensity = pixels_around_particle.mean()

                if mean_intensity < intensity_around_threshold:
                    keep_rows[row_i] = True
            particles = particles[keep_rows, :]

        particles[:, [0, 1]] *= pixel_size

        radius = features[['size']].to_numpy()[:, 0] # we use radius not diameter(size) for backward compatibility

        # plt.hist(features[['mass']].to_numpy(), bins=20)
        # plt.semilogy()
        # plt.savefig('hist.png')

        particle_diameter_calced = 2 * radius.mean() * pixel_size
            # there is a line in the DoGDetector source about this sqrt 2
        print(f'calced diameter {particle_diameter_calced:.3f}um')

        assert particles.shape[0] > 0, 'no particles were found'

        to_save = dict(
            #  particle_picklepath=picklepath,
            particles=particles, radius=radius, time_step=time_step,
            threshold=threshold, maxsize=maxsize, minmass=minmass, diameter=diameter, separation=separation,
            computation_time=time.time()-t0, depth_of_field=depth_of_field,
            pixel_size=pixel_size, num_timesteps=num_timesteps, particle_diameter=particle_diameter, particle_material=data.get('particle_material'),
            particle_diameter_calced=particle_diameter_calced,
            window_size_x=pixel_size*stack.shape[1], window_size_y=pixel_size*stack.shape[2],
            channel=data.get('channel'), NAME=data.get('NAME'),
            pack_frac_given=data.get('pack_frac_given'),
        )

        print(f'found {(particles.shape[0]/num_timesteps):.0f} particles per frame')
        if particle_diameter is not None and not np.isnan(particle_diameter):
            pack_frac = common.calc_pack_frac(particles, particle_diameter, stack.shape[0]*pixel_size, stack.shape[1]*pixel_size, data.get('dimension', 2))
            print(f'so packing fraction phi = {pack_frac:.3f}')

            to_save['pack_frac'] = pack_frac

        common.save_data(f'particle_detection/data/particles_{outfile}.npz', **to_save)
