from common import *
import sys
panel=sys.argv[1]
files=[root/'spec/route.md',root/'spec/design.md',ev/f'split_audit_{panel}.json',ev/f'join_{panel}.json',
       ev/f'panel_{panel}.json',res/f'prospective_rows_{panel}.csv',res/f'prospective_{panel}.csv',
       root/'scripts/panel.py',root/'scripts/binding.py',root/'scripts/inference.py']
if panel=='C':
    a=read(ev/'panel_A.json')['agreement']
    c=read(ev/'panel_C.json')['agreement']
    assert c['adequate'] and sum(a['min']<=d['mean']<=a['max'] for d in c['5']['levels'])>=3
    assert not read(ev/'panel_B.json')['agreement']['adequate']
    assert read(ev/'decision_A.json')['agreement']['decision']=='discovery-supported'
    files.extend([root/'spec/measurement_check.md',root/'spec/replication.md',root/'spec/screening.md',ev/'decision_A.json',ev/'panel_B.json',
        ev/'C_controls.json',ev/'lineage.json',ev/'gwps_file.json',ev/'essential_check.json',
        root/'scripts/score.py',root/'scripts/statistics_audit.py',root/'scripts/common.py',
        root/'scripts/experiment.py',root/'scripts/preflight.py',res/'scores_A.csv',res/'curves_A.csv'])
assert not (res/f'scores_{panel}.csv').exists()
stamp('frozen_'+panel,files,'Before any scoring or test label analysis on this panel. Restricted to training responses, controls and metadata.')
