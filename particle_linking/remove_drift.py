import common

for file in common.files_from_argv('particle_linking/data', 'trajs_'):
    data = dict(common.load(f'particle_linking/data/trajs_{file}.npz'))
    data['particles'] = common.remove_drift(data)
    common.save_particles(file, **data)
    common.save_trajs(file, **data)