"""
run_all.py -- rebuild every revision_v3 output, figure and number check from the pinned inputs in config.yaml.

  python run_all.py                     # run everything (checks input checksums first)
  python run_all.py --data-root PATH    # server mounted elsewhere (default: config.yaml data_root)
  python run_all.py --out PATH          # output folder (default: <data_root>/<config out>)
  python run_all.py --pin               # (re)compute input checksums into config.yaml, then stop
  python run_all.py --from 13 --only 13 # rerun part of the chain (step ids below)

Each step runs as its own Python process with the environment variables the scripts read; stdout/stderr go to
<out>/logs/<step>.log. Package versions are written to <out>/logs/environment.txt.
"""
import argparse, hashlib, os, shutil, subprocess, sys, time, platform
from importlib import metadata
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))

# step id, script, extra env (values with {OUT} are filled in), extra args
STEPS = [
    ('00', '00_map_fix.py', dict(MONTHLY_PKL='$MONTHLY_PKL_ORIG', SITES_MEMO='$SITES_MEMO_ORIG'), []),
    ('01', '01_departure_tables.py', {}, []),
    ('02', '02_where.py', {}, []),
    ('03', '03_when.py', {}, []),
    ('04', '04_gf_offset.py', {}, []),
    ('07', '07_mechanism.py', {}, []),
    ('08', '08_rootzone_productivity.py', {}, []),
    ('09', '09_dynamic_wetness.py', {}, []),
    ('10', '10_greenness_timing.py', {}, []),
    ('11', '11_variance_decomposition.py', {}, []),
    ('12', '12_weighted_hierarchical.py', {}, []),
    ('13', '13_within_site_and_matching.py', {}, []),
    ('14', '14_fig3_long_mapfix.py', {}, ['$FIG3_LONG_ORIG', '{OUT}/sites_memo_mapfix.csv', '{OUT}/fig3_long_mapfix.csv']),
    ('16', '16_matched_sites.py', {}, []),
    ('17a', '17a_global_points_mapfix.py', {}, []),
    ('17', '17_global_table_and_class_estimate.py', {}, []),
    ('05', '05_thought_experiment.py', {}, []),
    ('15', '15_global_classes_figure.py', {}, []),
    ('18', '18_dry_site_screen.py', {}, []),
    ('20', '20_global_uncertainty.py', {}, []),
]
FIGURES = [
    ('F0', 'figures/fig_data.py', {}, []),
    ('F1', 'figures/fig1.py', {}, []),
    ('F2', 'figures/fig2.py', {}, []),
    ('F3', 'figures/fig3.R', {}, []),          # needs Rscript with ggplot2, dplyr, patchwork, scales; skipped if Rscript is missing
    ('F4', 'figures/fig4.py', {}, []),
    ('F5', 'figures/fig5.py', {}, []),
    ('F16', 'figures/sfig16.py', {}, []),
    ('06', '06_check_numbers.py', {}, []),
    ('06b', '06b_check_remaining_numbers.py', {}, []),
]

def sha256(p):
    h = hashlib.sha256()
    if os.path.isdir(p):
        for f in sorted(os.listdir(p)):
            if not f.startswith('.'):
                h.update(f.encode()); h.update(sha256(os.path.join(p, f)).encode())
        return h.hexdigest()
    with open(p, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 20), b''): h.update(b)
    return h.hexdigest()

def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--data-root'); ap.add_argument('--out'); ap.add_argument('--pin', action='store_true')
    ap.add_argument('--from', dest='start'); ap.add_argument('--only', nargs='*'); ap.add_argument('--config', default=os.path.join(HERE, 'config.yaml'))
    a = ap.parse_args()
    cfg = yaml.safe_load(open(a.config)); root = a.data_root or cfg['data_root']
    out = a.out or os.path.join(root, cfg['out']); os.makedirs(os.path.join(out, 'logs'), exist_ok=True)
    inp = {k: os.path.join(root, v['path']) for k, v in cfg['inputs'].items()}
    if a.pin:
        for k, v in cfg['inputs'].items(): v['sha256'] = sha256(inp[k])
        head = ''.join(l for l in open(a.config) if l.startswith('#'))
        with open(a.config, 'w') as fh: fh.write(head + '\n' + yaml.safe_dump(cfg, sort_keys=False, width=200))
        print('pinned', len(inp), 'inputs'); return
    bad = [k for k, v in cfg['inputs'].items() if v.get('sha256') and sha256(inp[k]) != v['sha256']]
    missing = [k for k in inp if not os.path.exists(inp[k])]
    if missing or bad: sys.exit(f'inputs missing: {missing}; checksum changed: {bad}')
    env = dict(os.environ, OUT=out, PYTHONHASHSEED='0', MPLBACKEND='Agg', **inp,
               MONTHLY_PKL=f'{out}/monthly_mapfix.pkl', SITES_MEMO=f'{out}/sites_memo_mapfix.csv',
               GLOBAL_POINTS=f'{out}/global_points_terms_mapfix.csv', GLOBAL_AOA=f'{out}/global_points_aoa_mapfix.csv',
               FIG3_LONG=f'{out}/fig3_long_mapfix.csv', SBX_EC=os.path.dirname(inp['EC_DAILY']))
    with open(os.path.join(out, 'logs', 'environment.txt'), 'w') as fh:
        fh.write(f'python {sys.version}\nplatform {platform.platform()}\n')
        for d in sorted(metadata.distributions(), key=lambda d: d.metadata['Name'].lower()): fh.write(f"{d.metadata['Name']}=={d.version}\n")
        rs = shutil.which('Rscript')
        if rs:
            fh.write('\n# R\n' + subprocess.run([rs, '-e', 'suppressMessages({library(ggplot2);library(dplyr);library(patchwork);library(scales)}); print(sessionInfo())'],
                                                 capture_output=True, text=True).stdout)
        else: fh.write('\n# R: Rscript not found on this machine; Fig. 3 (figures/fig3.R) was not drawn here\n')
    steps = STEPS + FIGURES; ids = [s[0] for s in steps]
    if a.start: steps = steps[ids.index(a.start):]
    if a.only: steps = [s for s in steps if s[0] in a.only]
    fill = lambda v: inp[v[1:]] if v.startswith('$') else v.replace('{OUT}', out)
    for sid, script, extra, args in steps:
        e = dict(env, **{k: fill(v) for k, v in extra.items()}); t0 = time.time()
        log = os.path.join(out, 'logs', f'{sid}_{os.path.splitext(os.path.basename(script))[0]}.log')
        if script.endswith('.R'):
            rs = shutil.which('Rscript')
            if not rs:
                print(f'[{sid}] {script}: SKIPPED (Rscript not found; run `OUT={out} Rscript {os.path.join(HERE, script)}`)', flush=True); continue
            cmd = [rs, os.path.join(HERE, script)]
        else:
            cmd = [sys.executable, os.path.join(HERE, script)] + [fill(x) for x in args]
        with open(log, 'w') as fh:
            r = subprocess.run(cmd, env=e, stdout=fh, stderr=subprocess.STDOUT, cwd=out)
        print(f'[{sid}] {script}: {"ok" if r.returncode == 0 else "FAILED"} ({time.time() - t0:.0f} s) -> {log}', flush=True)
        if r.returncode: sys.exit(r.returncode)

if __name__ == '__main__':
    main()
