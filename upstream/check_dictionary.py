#!/usr/bin/env python3
"""Exercise declared route rules against historical code using synthetic field values only."""
import argparse
import csv
from pathlib import Path
import sys

BASE = Path(__file__).resolve().parent


def verify(root):
    sys.path.insert(0,str(root/"STAGE4_TARGETED_REVISION/code"))
    sys.path.insert(0,str(root/"stage5_targeted_supplement/run_20261120_132031/analysis_code"))
    import fields_ascii as fa
    from formulation_composition import classification
    checks = 0
    with (BASE/"formulation_dictionary.tsv").open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f,delimiter="\t"))
    assert len(rows)==19
    for row in rows:
        source, field, rule, answer = (row[k] for k in ("source","field","criterion","evidence"))
        for term in rule.split(" | "):
            value = "" if term=="blank" else term
            if source=="ASCII" and field=="ROUTE":
                value = "TOPICAL" if term.startswith("Any other") else value
                assert fa.sema_route_code(value)==("" if answer=="none" else answer)
            elif source=="ASCII" and field=="DOSE_FORM, DRUGNAME":
                assert fa.sema_form(value)=={answer}
            elif source=="ASCII" and field in ("DRUGNAME","NDA_NUM"):
                test = dict(route="",dose_form="",drugname="",nda_num="")
                test[field.lower()] = value
                evidence = fa.sema_evidence([test],{"drug_link_status":"unavailable"})
                assert set().union(*evidence.values())=={answer}
            elif source=="XML" and field=="drugadministrationroute":
                value="061" if term.startswith("Any other") else value
                xml = {"drug_link_status":"unique_suspect_no_ascii_ss",
                       "fields":{"drugadministrationroute":[value]}}
                evidence = fa.sema_evidence([],xml)
                assert set().union(*evidence.values())==(set() if answer=="none" else {answer})
            else:
                continue
            checks+=1
    for drug in ("OZEMPIC","WEGOVY","SEMAGLUTIDE"):
        evidence=fa.sema_evidence([dict(route="",dose_form="",drugname=drug,nda_num="")],
                                  {"drug_link_status":"unavailable"})
        assert not evidence
        checks+=1
    for value in ("BUCCAL TABLET","SUBLINGUAL TABLET","VAGINAL TABLET"):
        assert fa.sema_form(value)=={"other_route"}
        checks+=1
    for status in ("multiple_matched_suspect_nodes","ascii_same_molecule_ss","no_matched_suspect_node"):
        xml = {"drug_link_status":status,"fields":{"drugadministrationroute":["048"],"drugdosageform":["TABLET"]}}
        assert not fa.sema_evidence([],xml)
        checks+=1
    for kinds, answer in ((set(),"uncertain_or_other"),({"other_route"},"uncertain_or_other"),
                          ({"oral"},"oral_evidence"),({"injection"},"injectable_evidence"),
                          ({"oral","injection"},"conflicting_evidence"),
                          ({"oral","other_route"},"conflicting_evidence"),
                          ({"injection","other_route"},"conflicting_evidence")):
        assert classification(kinds)==answer
        checks+=1
    print("Passed",checks,"synthetic formulation checks.")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--project-root",type=Path,default=BASE/"project_template")
    args=ap.parse_args()
    verify(args.project_root.resolve())
