"""Arithmetic only on the published design and reference points. See direction_d_screens.md."""
from pathlib import Path
import json
from t240_pulse import burn

ROOT = Path(__file__).resolve().parents[1]


def main():
    out = ROOT/"findings/t250_families.json"
    # Simpson2026a, Tables 6 and 9. Use deposited powers. Good-curvature heat also enters radiation.
    # Hold other channels fixed for the Q10 sensitivity. Units MW and MJ.
    dipole = {}
    for name,pf,thermal,bad,good,aux,rad,cond,tau in [
           ("A",667,543,113,20.,44.5,41.5,136.,3.5),
           ("B",237,263,40.2,7.1,15.8,16.6,46.5,5.9)]:
        if abs(bad+good+aux-rad-cond)>1.e-8:
            raise ArithmeticError("Table 9 energy")
        dipole[name] = dict(table6_s=tau, table9_Q15_s=thermal/cond,
                            fixed_profile_Q10_s=thermal/(cond-aux+pf/10),
                            table6_implied_conduction_MW=thermal/tau, table9_conduction_MW=cond)
    budgets=json.loads((ROOT/"findings/t243_budget.json").read_bytes())
    times={k:b["full"]["required_n_tau"]/2e20 for k,b in budgets.items()}
    pulse=burn(1e23,2.,4.,16.e-6)
    result=dict(test="T-250", dipole_s=dipole, reference_s=times,
                target_over_2ms={k:t/.002 for k,t in times.items()}, pinch=pulse)
    print(result)
    tmp=out.with_suffix(".tmp")
    tmp.write_text(json.dumps(result,indent=1,allow_nan=False)+"\n",encoding="utf8")
    tmp.replace(out)


if __name__=="__main__":
    main()
