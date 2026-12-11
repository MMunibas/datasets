from asparagus import Asparagus
model = Asparagus(
    config='aaa.json', #change name
    data_file='aaa-all.npz', #change name
    data_source=['aaa_12500.npz'], #change files to be used for training
    model_directory='aaa', #change name
    model_properties=['energy', 'forces', 'dipole'],
    data_num_train=0.8,
    data_num_valid=0.1,
    data_num_test=0.1,
    data_seed=42,
    #model_num_threads=10,
    trainer_max_epochs=2000,
    trainer_max_gradient_norm=None,
    )
model.train()
model.test(
    test_datasets='all',
    test_directory=model.get('model_directory'))
