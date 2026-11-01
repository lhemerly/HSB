#!/usr/bin/env python3
"""Audit the synthetic labelmap, supplied inlet and fitting chain; retain failures."""
import bisect
import csv
import hashlib
import json
import math
import sys
from pathlib import Path

if len(sys.argv) != 9:
    raise SystemExit("usage: python3 audit_labelmap_flow_fit_demo.py LABELMAP SEG_DIR PREP_DIR INLET_DIR OBS_DIR FIT_DIR INLET_HOLDOUT_DIR OUTLET_HOLDOUT_DIR")
labelmap, seg_dir, prep_dir, flow_dir, obs_dir, fit_dir, inlet_dir, outlet_dir = map(Path, sys.argv[1:])
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
def read(path):
    return json.loads(path.read_bytes())
def observations(path):
    with path.open(newline="") as f:
        return [(float(r["time"]), float(r["value"]), float(r["stddev"])) for r in csv.DictReader(f)]
def residuals(path, field, data):
    with path.open(newline="") as f:
        rows = [(float(r["time"]), float(r["y"])) for r in csv.DictReader(f) if r["name"] == field]
    if len(rows) < 2 or any(a[0] >= b[0] for a,b in zip(rows,rows[1:])):
        raise ValueError("invalid solver grid")
    times = [r[0] for r in rows]
    values = []
    for time, value, sigma in data:
        upper = bisect.bisect_left(times,time)
        if upper == len(rows) or time < times[0] or sigma <= 0:
            raise ValueError("invalid observation")
        if times[upper] == time:
            prediction = rows[upper][1]
        else:
            lower = upper-1
            fraction = (time-times[lower])/(times[upper]-times[lower])
            prediction = (1-fraction)*rows[lower][1]+fraction*rows[upper][1]
        values.append((prediction-value)/sigma)
    if not values or any(not math.isfinite(x) for x in values):
        raise ValueError("invalid residual")
    return values
def rms(values):
    return math.sqrt(sum(x*x for x in values)/len(values))
fit = read(fit_dir/"fit.json")
cfg = read(fit_dir/"config.json")
seg = read(seg_dir/"import.json")
geometry = read(prep_dir/"geometry.json")
prepared_case = read(prep_dir/"case.json")
provenance = fit["prepared_input_provenance"]
if (seg["input"]["kind"] != "synthetic demo" or seg["surface"]["sha256"] != sha(seg_dir/"surface.vtp") or
    seg["mask"]["sha256"] != sha(seg_dir/"mask.nrrd") or seg["labelmap_sha256"] != sha(labelmap) or
    geometry["surface_sha256"] != sha(seg_dir/"surface.vtp") or geometry["setup_sha256"] != sha(prep_dir/"setup.json") or
    geometry["source_case_sha256"] != sha(prep_dir/"source-case.json") or geometry["prepared_case_sha256"] != sha(prep_dir/"case.json") or
    fit["source_sha256"] != sha(flow_dir/"case.json") or provenance["segmentation_record_sha256"] != sha(seg_dir/"import.json") or
    provenance["vessel_preparation_record_sha256"] != sha(prep_dir/"geometry.json") or provenance["fit_varies_geometry_parameter"] is not False or
    provenance["surface_sha256"] != sha(seg_dir/"surface.vtp") or provenance["mask_sha256"] != sha(seg_dir/"mask.nrrd") or
    provenance["dicom_content_set_sha256_asserted"] != seg["input"]["content_set_sha256"] or
    provenance["segmentation_record_kind"] != "imported-labelmap" or provenance["labelmap_sha256"] != sha(labelmap) or provenance["selected_label_asserted"] != 2):
    raise ValueError("image-to-case provenance mismatch")
for src,name in [(seg_dir/"import.json","import.json"),(prep_dir/"geometry.json","vessel-geometry.json"),(prep_dir/"setup.json","vessel-setup.json"),(prep_dir/"source-case.json","vessel-source-case.json")]:
    if sha(src) != sha(fit_dir/"input-provenance"/name):
        raise ValueError("retained provenance snapshot mismatch")
flow_record=read(flow_dir/"inlet-preparation.json")
flow_input=fit["inlet_input_provenance"]
flow_case=read(flow_dir/"case.json")
flow_config=read(flow_dir/"config.json")
if (flow_record["source_sha256"] != sha(prep_dir/"case.json") or flow_record["case_sha256"] != sha(flow_dir/"case.json") or
    flow_record["waveform_sha256"] != sha(flow_dir/"waveform.csv") or flow_record["config_sha256"] != sha(flow_dir/"config.json") or
    flow_input["inlet_source_case_sha256"] != sha(prep_dir/"case.json") or flow_input["inlet_case_sha256"] != sha(flow_dir/"case.json") or
    flow_input["inlet_preparation_sha256"] != sha(flow_dir/"inlet-preparation.json") or flow_input["waveform_sha256"] != sha(flow_dir/"waveform.csv") or
    flow_input["fit_varies_inlet_values"] is not False or flow_input["fit_observation_matches_waveform"] != [False,False]):
    raise ValueError("inlet provenance mismatch")
for name in ("source-case.json","waveform.csv","config.json","inlet-preparation.json"):
    if sha(flow_dir/name) != sha(fit_dir/"inlet-provenance"/name):
        raise ValueError("inlet snapshot mismatch")
with (flow_dir/"waveform.csv").open(newline="") as f:
    wave=[(float(r["time"])*flow_config["time_case_units_per_data_unit"]+flow_config["time_offset_case_units"], float(r["value"])*flow_config["flow_case_units_per_data_unit"]+flow_config["flow_offset_case_units"]) for r in csv.DictReader(f)]
expected_flow_case=json.loads(json.dumps(prepared_case))
expected_flow_case["boundary_conditions"][0]["bc_values"]["t"]=[x[0] for x in wave]
expected_flow_case["boundary_conditions"][0]["bc_values"]["Q"]=[x[1] for x in wave]
if flow_config["schema"] == "heart-0d-inlet-setup-v2":
    rho=flow_config["solver_rho_infty"]
    old=expected_flow_case["simulation_parameters"].get("rho_infty")
    override=flow_record["integrator_override"]
    if override["previous_present"] != ("rho_infty" in expected_flow_case["simulation_parameters"]) or override["previous"] != old or override["selected"] != rho:
        raise ValueError("integrator override receipt mismatch")
    expected_flow_case["simulation_parameters"]["rho_infty"]=rho
if flow_case != expected_flow_case:
    raise ValueError("inlet case changed other fields")
R=prepared_case["vessels"][0]["zero_d_element_values"]["R_poiseuille"]
original_case=read(prep_dir/"source-case.json")
original_case["vessels"][0]["zero_d_element_values"]["R_poiseuille"]=R
if original_case != prepared_case:
    raise ValueError("prepared case changed fields beyond vessel resistance")
assumptions=geometry["assumptions"]
expected_r=sum(8*math.pi*assumptions["viscosity_pa_s"]*section["length_m"]/section["area_m2"]**2 for section in geometry["sections"])*assumptions["resistance_case_units_per_si"]
if not math.isclose(R, expected_r, rel_tol=1e-12) or R != geometry["resistance_in_case_units"]:
    raise ValueError("section resistance mismatch")
inlet = observations(obs_dir/"calibration-inlet.csv")
outlet = observations(obs_dir/"calibration-outlet.csv")
hold_in = observations(obs_dir/"holdout-inlet.csv")
hold_out = observations(obs_dir/"holdout-outlet.csv")
sets = [{x[0] for x in series} for series in (inlet,outlet,hold_in)]
if any(sets[i] & sets[j] for i in range(3) for j in range(i+1,3)) or {x[0] for x in hold_out} != sets[2]:
    raise ValueError("calibration and holdout time sets are not as declared")
if (fit["schema"] != "heart-svzerod-grid-fit-result-v3" or fit["status"] != "completed" or
    fit["config_sha256"] != sha(fit_dir/"config.json") or
    fit["observations_sha256"] != sha(obs_dir/"calibration-inlet.csv") or
    fit["additional_observation_files"][0]["sha256"] != sha(obs_dir/"calibration-outlet.csv") or
    sha(fit_dir/"observations-001.csv") != sha(obs_dir/"calibration-outlet.csv") or
    cfg["objective"] != "standardized_rmse"):
    raise ValueError("fit input mismatch")
channels = [cfg, cfg["additional_channels"][0]]
if any([c[x] for x in ("time_scale","time_offset","value_scale","value_offset")] != [1,0,1,0] for c in channels):
    raise ValueError("unexpected transforms")
results = []
for i,row in enumerate(fit["candidate_results"]):
    directory = fit_dir/f"candidate-{i:03}"
    run = read(directory/"execution.json")
    comparison = read(directory/"fit-comparison.json")
    if (row["directory"] != directory.name or row["candidate_index"] != i or
        row["run_receipt_sha256"] != sha(directory/"execution.json") or
        row["comparison_sha256"] != sha(directory/"fit-comparison.json") or
        run["result"]["csv_sha256"] != sha(directory/"output.csv") or
        run["source_sha256"] != fit["source_sha256"] or run["solver_sha256"] != fit["solver_sha256"] or
        [(c["pointer"],c["replacement"]) for c in run["changes"]] != [(cfg["pointer"],row["parameter_value"]),(cfg["second_parameter"]["pointer"],row["second_parameter_value"]) ] or
        comparison["additional_comparisons"][0]["observations_sha256"] != sha(obs_dir/"calibration-outlet.csv")):
        raise ValueError("candidate provenance mismatch")
    effective = read(directory/"case.json")
    expected_case = json.loads(json.dumps(flow_case))
    expected_case["boundary_conditions"][1]["bc_values"]["Rp"] = row["parameter_value"]
    expected_case["boundary_conditions"][1]["bc_values"]["Rd"] = row["second_parameter_value"]
    if effective != expected_case or run["case_sha256"] != sha(directory/"case.json"):
        raise ValueError("candidate changed unexpected fields or case hash differs")
    residual_in = residuals(directory/"output.csv",cfg["field"],inlet)
    residual_out = residuals(directory/"output.csv",channels[1]["field"],outlet)
    calculated = rms(residual_in+residual_out)
    if not math.isclose(calculated,row["score"],rel_tol=1e-11,abs_tol=1e-11):
        raise ValueError("pooled score mismatch")
    if not math.isclose(rms(residual_in),comparison["comparison"]["standardized_rmse"],rel_tol=1e-11,abs_tol=1e-11) or not math.isclose(rms(residual_out),comparison["additional_comparisons"][0]["comparison"]["standardized_rmse"],rel_tol=1e-11,abs_tol=1e-11):
        raise ValueError("individual channel score mismatch")
    results.append((row["parameter_value"],row["second_parameter_value"],calculated))
expected = [(a,b) for a in [980,990,1000,1010,1020] for b in [980,990,1000,1010,1020]]
if [(x[0],x[1]) for x in results] != expected:
    raise ValueError("incorrect candidate grid")
minimum = min(x[2] for x in results)
selected = [i for i,x in enumerate(results) if x[2]-minimum <= cfg["near_best_score_delta"]]
if fit["near_best"]["candidate_indices"] != selected:
    raise ValueError("recorded score band differs from reconstructed scores")
fit_gate = selected == [12] and [fit["best_value"],fit["best_second_value"]] == [1000,1000] and minimum < 0.2 and sorted(x[2] for x in results)[1]-minimum >= 1
hold_scores = []
for field,data,directory,name in [(cfg["field"],hold_in,inlet_dir,"holdout-inlet.csv"),(channels[1]["field"],hold_out,outlet_dir,"holdout-outlet.csv")]:
    report = read(directory/"comparison.json")
    calculated = rms(residuals(fit_dir/"candidate-012"/"output.csv",field,data))
    if (report["observation_sha256"] != sha(obs_dir/name) or report["run_receipt_sha256"] != sha(fit_dir/"candidate-012"/"execution.json") or not math.isclose(calculated,report["result"]["standardized_rmse"],rel_tol=1e-11,abs_tol=1e-11)):
        raise ValueError("holdout identity or score mismatch")
    hold_scores.append(calculated)
with (fit_dir/"candidate-012"/"output.csv").open(newline="") as f:
    flow_rows=[(float(r["time"]),float(r["y"])) for r in csv.DictReader(f) if r["name"]=="flow:INFLOW:branch0_seg0"]
def expected_flow(time):
    phase=time%wave[-1][0]
    j=bisect.bisect_left([x[0] for x in wave],phase)
    if j==0 or wave[j][0]==phase: return wave[j][1]
    fraction=(phase-wave[j-1][0])/(wave[j][0]-wave[j-1][0])
    return (1-fraction)*wave[j-1][1]+fraction*wave[j][1]
expected_samples=read(fit_dir/"candidate-012"/"execution.json")["expected_samples"]
if len(flow_rows)!=expected_samples or flow_rows[0][0]!=0:
    raise ValueError("unexpected flow output grid")
initial_flow_error=flow_rows[0][1]-expected_flow(0)
positive_errors=[(t,abs(q-expected_flow(t))) for t,q in flow_rows if t>0]
max_flow_error=max(e for _,e in positive_errors)
post_start_max=max(e for t,e in positive_errors if t>=0.02)
flow_tolerance = 1e-5 if flow_config["schema"] == "heart-0d-inlet-setup-v2" else 0.1
flow_gate=max_flow_error<flow_tolerance
holdout_gate=all(score < 0.2 for score in hold_scores)
passed=flow_gate and fit_gate and holdout_gate
print(json.dumps({"status":"passed" if passed else "acceptance_failed","fit_gate":"passed" if fit_gate else "failed","pressure_holdout_gate":"passed" if holdout_gate else "failed","predeclared_flow_gate":"passed" if flow_gate else "failed","flow_tolerance":flow_tolerance,"initial_flow_error":initial_flow_error,"max_positive_time_flow_error":max_flow_error,"post_0_02_flow_max_posthoc":post_start_max,"inlet_preparation_sha256":sha(flow_dir/"inlet-preparation.json"),"waveform_sha256":sha(flow_dir/"waveform.csv"),"scope":"synthetic labelmap and supplied flow to same-model numerical fit; no clinical validation","candidate_count":len(results),"geometry_resistance_case_units":R,"import_record_sha256":sha(seg_dir/"import.json"),"labelmap_sha256":sha(labelmap),"geometry_record_sha256":sha(prep_dir/"geometry.json"),"calibration_counts":[len(inlet),len(outlet)],"holdout_counts":[len(hold_in),len(hold_out)],"selected_pair":[1000,1000],"combined_standardized_rmse":minimum,"runner_up_standardized_rmse":sorted(x[2] for x in results)[1],"near_best_indices":selected,"holdout_standardized_rmse":hold_scores,"fit_receipt_sha256":sha(fit_dir/"fit.json"),"inlet_calibration_sha256":sha(obs_dir/"calibration-inlet.csv"),"outlet_calibration_sha256":sha(obs_dir/"calibration-outlet.csv"),"inlet_holdout_sha256":sha(obs_dir/"holdout-inlet.csv"),"outlet_holdout_sha256":sha(obs_dir/"holdout-outlet.csv")},indent=2))

if not passed:
    raise SystemExit(1)
