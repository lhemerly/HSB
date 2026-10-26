#!/usr/bin/env python3
"""Audit training splits/scaling and native source-unit temporal parity.

Parity is a software check. Neither research candidate is a validated 3D solver.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read(path):
    return json.loads(path.read_text())


def equal(actual, expected):
    np.testing.assert_allclose(actual, expected, rtol=2e-14, atol=2e-14)


def audit(folder, output):
    config=read(folder/"training-config.json");norm=read(folder/"normalization.json")
    result=read(folder/"evaluation.json");model=read(folder/"model.json")
    history=read(folder/"training-progress.json")
    assert sha(folder/"train_script.py")==config["script_sha256"]
    for key, name in [("model_sha256","model.json"),("sample_sha256","sample.npz"),
                      ("normalization_sha256","normalization.json"),("training_config_sha256","training-config.json")]:
        assert sha(folder/name)==result[key]
    sample=np.load(folder/"sample.npz",allow_pickle=False)
    positions=sample["positions"];state=sample["state"];edges=sample["edges"];ids=sample["source_point_indices"]
    assert state.shape==(80,config["node_count"],4) and positions.shape==(config["node_count"],3)
    assert np.isfinite(state).all() and np.isfinite(positions).all()
    assert np.all(np.diff(ids)>0) and ids[0]>=0 and ids[-1]<441558
    assert edges.shape==(config["edge_count"],2) and edges.min()>=0 and edges.max()<len(positions)
    pairs=set(map(tuple,edges.tolist()));assert len(pairs)==len(edges)
    assert all((b,a) in pairs and a!=b for a,b in pairs)
    train=config["training_transitions"];val=config["validation_transitions"];test=config["test_transitions"]
    assert not(set(train)&set(val) or set(train)&set(test) or set(val)&set(test))
    assert max(train)<min(val) and max(val)<min(test)
    assert max(train)+1<=min(val) and max(val)+1<=min(test)
    equal(norm["state_mean"],state[norm["fit_state_indices"]].astype(np.float64).mean(axis=(0,1)))
    equal(norm["state_std"],state[norm["fit_state_indices"]].astype(np.float64).std(axis=(0,1)))
    equal(norm["position_center"],positions.astype(np.float64).mean(axis=0))
    equal(norm["position_scale"],np.ptp(positions.astype(np.float64),axis=0).max())
    assert norm["fit_transition_start_indices"]==train
    kind=norm.get("formulation","increment")
    if kind=="increment":
        delta=state[np.array(train)+1].astype(np.float64)-state[train].astype(np.float64)
        equal(norm["increment_mean"],delta.mean(axis=(0,1)));equal(norm["increment_std"],delta.std(axis=(0,1)))
    else:
        assert kind=="second_difference" and min(train)>=1
        delta=state[1:48].astype(np.float64)-state[:47].astype(np.float64)
        equal(norm["increment_mean"],delta.mean(axis=(0,1)));equal(norm["increment_std"],delta.std(axis=(0,1)))
        curvature=state[np.array(train)+1].astype(np.float64)-2*state[train].astype(np.float64)+state[np.array(train)-1].astype(np.float64)
        equal(norm["output_mean"],curvature.mean(axis=(0,1)));equal(norm["output_std"],curvature.std(axis=(0,1)))
    best=min(history,key=lambda x:x["validation_normalized_increment_mse"])
    assert best["step"]==result["selected_step"]
    assert best["validation_normalized_increment_mse"]==result["selection_validation_loss"]
    assert result["training_updated_weights"]==(result["selected_step"]>0)
    assert model["decoder"]["layers"][-1]["weight"]["columns"]==4
    assert model["node_encoder"]["layers"][0]["weight"]["rows"]==(10 if kind=="increment" else 14)
    reference=read(folder/"native-reference/reference.json")
    assert sha(folder/"native-reference/model.json")==result["model_sha256"]
    for stage in reference["trace"]:assert sha(folder/"native-reference"/stage["file"])==stage["sha256"]
    predictions=np.load(folder/"test-predictions.npz",allow_pickle=False)
    np.testing.assert_array_equal(predictions["truth"],state[np.array(test)+1].astype(np.float64))
    normalized={k:norm[k] for k in ["state_mean","state_std","increment_mean","increment_std","position_center","position_scale"]}
    normalized["output_mean"]=norm.get("output_mean",norm["increment_mean"])
    normalized["output_std"]=norm.get("output_std",norm["increment_std"])
    record={"schema":"hemo-mgn-source-ordinal-rollout-v1","source_units":"unverified_publisher_units",
            "formulation":kind,"normalization":normalized,"positions":positions.tolist(),"directed_edges":edges.tolist(),
            "previous":state[test[0]-1].tolist(),"current":state[test[0]].tolist(),
            "initial_snapshot_index":test[0],"steps":len(test)}
    with output.open("x") as stream:json.dump(record,stream,separators=(",",":"),allow_nan=False);stream.write("\n")
    print(json.dumps({"audited":True,"formulation":kind,"selected_step":result["selected_step"],
                      "split_unit":"same geometry; no independent anatomy","normalization_fit_verified":True,
                      "selected_by_validation_only":True,"native_input_sha256":sha(output)}))


def compare(folder,native,output):
    info=read(native/"native.json");norm=read(folder/"normalization.json")
    evaluation=read(folder/"evaluation.json")
    expected=np.load(folder/"test-predictions.npz",allow_pickle=False)["rollout_prediction"]
    values=np.fromfile(native/"frames.f64",dtype='<f8')
    assert list(expected.shape)==info["shape"] and values.size==expected.size
    assert info["source_units"]=="unverified_publisher_units" and not info["physical_time_resolved"]
    assert info["maximum_repeat_difference"]==0.
    values=values.reshape(expected.shape)
    assert np.isfinite(values).all()
    difference=values-expected;scaled=difference/np.array(norm["state_std"])
    maximum=float(np.abs(scaled).max());rmse=float(np.sqrt(np.mean(scaled**2)))
    assert maximum<=1e-4 and rmse<=2e-5,(maximum,rmse)
    errors=[]
    for k,name in enumerate(["x_velocity","y_velocity","z_velocity","absolute_pressure"]):
        errors.append({"channel":name,"maximum_absolute_difference_source_units":float(np.abs(difference[...,k]).max()),
                       "rmse_source_units":float(np.sqrt(np.mean(difference[...,k]**2)))})
    report={"passed":True,"scope":"Native-versus-PyTorch source-unit trajectory parity; NOT scientific model acceptance",
            "native":info,"frames":expected.shape[0],"nodes":expected.shape[1],"channel_errors":errors,
            "maximum_difference_over_training_state_std":maximum,"rmse_over_training_state_std":rmse,
            "acceptance":{"maximum_difference_over_training_state_std":1e-4,"rmse_over_training_state_std":2e-5,"exact_repeats":True},
            "selected_training_step":evaluation["selected_step"],"training_updated_weights":evaluation["training_updated_weights"],
            "native_values_sha256":sha(native/"frames.f64"),"python_predictions_sha256":sha(folder/"test-predictions.npz"),
            "evaluation_sha256":sha(folder/"evaluation.json"),"model_suitable_for_physiological_use":False,
            "physical_time_metadata_resolved":False,"si_mapping_verified":False,"full_system_complete":False}
    with output.open("x") as stream:json.dump(report,stream,indent=2,allow_nan=False);stream.write("\n")
    print(json.dumps({"passed":True,"frames":expected.shape[0],"nodes":expected.shape[1],
                      "maximum_scaled_difference":maximum,"rmse_scaled_difference":rmse,"backend":info["backend"]}))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    commands=parser.add_subparsers(dest="command",required=True)
    a=commands.add_parser("audit");a.add_argument("folder",type=Path);a.add_argument("output",type=Path)
    c=commands.add_parser("compare");c.add_argument("folder",type=Path);c.add_argument("native",type=Path);c.add_argument("output",type=Path)
    args=parser.parse_args()
    if args.command=="audit":audit(args.folder,args.output)
    else:compare(args.folder,args.native,args.output)


if __name__=="__main__":main()
