"""Publication audit replay of the T-304 G5 refinement at 32,768 births (16 groups, streams 910-925).

The archived refinement (16,384 births, groups 910-917) passes the 0.01 difference mark but misses the 3-SE
resolution item by 2.7e-6 (3 x 0.003334235 = 0.0100027). Doubling the births brings 3 SE to about 0.0071, so the
item can be decided. Groups 918-925 are not used anywhere else in T-304 (the pilot is on 950-953).

t304_sloshing.py is imported, not edited: T-304, T-308 and T-322 record its hash as part of their code identity.
Output goes to its own folder and never to logs/t304 or findings/.

Start through the launcher only:
  .venv/Scripts/pythonw.exe scripts/launch.py --slot gpu --name prg01-g5b32k --expect-seconds 40 --detach \
      --log logs/prg01-g5b32k.log -- scripts/prg_t304_g5b_32k.py > logs/prg01-g5b32k.out 2>&1
"""
import json
import sys
from pathlib import Path
from time import monotonic

import t304_sloshing as M

ROOT = Path(__file__).resolve().parents[1]
UNITS = ROOT/"logs/prg01_304_32k"
N_GROUPS = 16


def main(device="cuda:0"):
    from opentrap.runctl import PauseRequest, lower_priority
    lower_priority()
    M.UNITS = UNITS
    M.BACKUP = UNITS/"mirror"
    M.OUT = UNITS/"t304_sloshing.json"
    if (UNITS/"g5b_32k.json").exists():
        print("refusing to overwrite", UNITS/"g5b_32k.json")
        return 2
    M.wp.init()
    pause = PauseRequest()

    def check():
        if pause.requested():
            raise InterruptedError
    ts = monotonic()
    try:
        doc = M.g5_big(device, check, n_groups=N_GROUPS)
    except InterruptedError:
        return 75
    doc["wall_s"] = monotonic()-ts
    doc["identity"] = M.code_identity()
    doc["replay"] = dict(n_groups=N_GROUPS, groups=[910, 910+N_GROUPS-1], archived="logs/t304/units/g5b.json")
    doc = M.save("g5b_32k.json", doc)
    print(json.dumps(doc["ok"]), json.dumps(doc["report"], indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
