from asparagus import Asparagus
model = Asparagus(
    config='AMA_well.json',
    data_file='AMA_well.db',
    data_source=['ama_rem_well.npz'],
    model_directory='AMA_well',
    model_properties=['energy', 'forces', 'dipole'],
    device='cuda',
    data_num_train=0.8,
    data_num_valid=0.1,
    data_num_test=0.1,
    #model_num_threads=10,
    trainer_max_epochs=1000,
    trainer_max_gradient_norm=None,
    )
model.train()
model.test(
    test_datasets='all',
    test_save_csv=True,
    Test_directory=model.get('model_directory'))
