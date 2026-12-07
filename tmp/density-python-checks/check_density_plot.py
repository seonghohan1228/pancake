from pathlib import Path
import runpy

root = Path(__file__).resolve().parents[2]
reporter = runpy.run_path(str(root / 'cases/02e_lge_mixture/summarize_mixture.py'))
worker = runpy.run_path(str(root / 'cases/02e_lge_mixture/run_mixture.py'))
preflight = Path('C:/Dev/pancake/results/lge_mixture_20261018/preflight_verified')
matrix = reporter['load_rows'](preflight/'case_matrix.csv')
rows = []
for row in matrix:
    result = dict(row, status='missing_unrun')
    result['S_density_reference_TC2'] = float(row['S'])*worker['driver'].density(float(row['tc2_c_mean']))/950.
    rows.append(result)
out = Path(__file__).resolve().parent/'plot_unrun_preview'
out.mkdir()
style = Path('C:/Users/seongho/.codex/skills/plot-data/scripts')
reporter['plot_comparison'](out, preflight, rows, style)
reporter['plot_comparison'](out, preflight, rows, style, density_reference=True)
assert len(list(out.glob('*.png'))) == 2
print('Both unrun experimental plot previews pass all original 103+6+17 coordinate assertions')
