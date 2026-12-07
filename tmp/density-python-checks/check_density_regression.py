from pathlib import Path
import json
import runpy
import subprocess

root = Path(__file__).resolve().parents[2]
worker_path = root / 'cases/02e_lge_mixture/run_mixture.py'
worker = runpy.run_path(str(worker_path))
git = Path('C:/Users/seongho/.cache/codex-runtimes/codex-primary-runtime/dependencies/native/git/cmd/git.exe')
original_source = subprocess.check_output([str(git), 'show', 'HEAD:cases/02e_lge_mixture/run_mixture.py'], cwd=root, text=True)
original = {'__file__': str(worker_path), '__name__': 'original_worker'}
exec(compile(original_source, str(worker_path), 'exec'), original)
preflight = Path('C:/Dev/pancake/results/lge_mixture_20261018/preflight_verified')
destination = Path(__file__).resolve().parent / 'real_preflight'
destination.mkdir()
original['prepare'](preflight, destination / 'old_constant')
worker['prepare'](preflight, destination / 'new_constant')
for path in (destination / 'old_constant').iterdir():
    assert path.read_bytes() == (destination / 'new_constant' / path.name).read_bytes(), path.name
worker['prepare'](preflight, destination / 'linear', 'LINEAR_TEMPERATURE')
worker['check_inputs'](destination / 'new_constant', destination / 'constant_check.json')
worker['check_inputs'](destination / 'linear', destination / 'linear_check.json', 'LINEAR_TEMPERATURE')
configs = {}
for model in ('new_constant', 'linear'):
    configs[model] = {}
    for index in range(1, 18):
        key = f'M{index:02d}'
        args = worker['options'](destination/model, destination/'work', None, None)
        args.materials = str(destination/model/f'{key}_setup.json')
        campaign = worker['driver'].Campaign(args)
        configs[model][key] = worker['parse_config'](campaign.config_for(campaign.cases[key], .5, 300., 60., 100., destination/'unused'))
for key, constant in configs['new_constant'].items():
    linear = configs['linear'][key]
    delta = {name for name in constant if constant[name] != linear[name]}
    assert delta == {'rho_cp', 'density_model', 'density_temperature_intercept', 'rho', 'mu', 'solution_table_file'}, (key, delta)
print(json.dumps({'constant_prepared_files_byte_identical': len(list((destination/'old_constant').iterdir())),
                  'real_cases_each_scenario_checked': 17, 'rendered_delta_keys': sorted(delta)}))
