"""Change series labels on a private, temporary copy of the S1 plotting code."""
from pathlib import Path
import shutil,tempfile,sys
target=Path(sys.argv[1]).resolve()
target.mkdir(exist_ok=True,parents=True)
with tempfile.TemporaryDirectory() as base:
    p=Path(base)/'S1'
    shutil.copytree('work/S1',p)
    for name in ('plates','graphic','transfer_plot','render'):
        fn=p/(name+'.py');s=fn.read_text()
        s=s.replace('Earlier merger','Transitive (E)').replace('Current merger','All-pairs (C)')
        s=s.replace('Earlier (E)','Transitive (E)').replace('Current (C)','All-pairs (C)')
        s=s.replace("['Earlier','Current']","['Transitive','All-pairs']").replace('Current minus earlier (percentage points)','All-pairs minus transitive (percentage points)')
        s=s.replace('["Per room", "Earlier", "Current"]','["Per room", "Transitive", "All-pairs"]')
        s=s.replace("['Centre','Mesh'],['Transitive','All-pairs']","['Centre','Mesh'],['E','C']")
        s=s.replace("txt(.5,.943,'How well does surface agreement reflect wall reconstruction?'","txt(.5,.943,'Can surface agreement conceal wall errors?'")
        fn.write_text(s)
    sys.path.insert(0,str(p))
    import plates,render,transfer_plot,graphic
    plates.out=render.out=target
    plates.hero();plates.changes();plates.linked()
    render.buildings();transfer_plot.build(target)
    graphic.build(target)
