#!/usr/bin/env python3
"""Train an explicitly scoped pressure/velocity ordinal research checkpoint.

Pinned AneuG stable_1, sampled point graph, ordinal increments or second differences.
No physical timestamps, SI conversion, boundary labels or mesh cells invented.
No claim of held-out anatomy, physiological validity or conservative dynamics.
Uses the project's DeepMind-order operator equations, not unlicensed upstream code.
"""
import argparse
import copy
import hashlib
import json
import math
from pathlib import Path
import platform
import time

import numpy as np
from scipy.spatial import cKDTree
import torch

from fetch_aneug_assets import MANIFEST, verify
from meshgraphnet_reference import SCHEMA, evaluate, matrix

CHANNELS = ["x_velocity", "y_velocity", "z_velocity", "absolute_pressure"]
TRAIN = list(range(48))
VALIDATION = list(range(48, 64))
TEST = list(range(64, 79))
SEED = 20261026


def sha(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def save_json(path, value):
    with path.open("x") as stream:
        json.dump(value, stream, separators=(",", ":"), allow_nan=False)
        stream.write("\n")


def prepare(root, count, neighbors, formulation):
    manifest = json.loads(MANIFEST.read_text())
    item = next(x for x in manifest["files"] if x["path"].endswith("/blood_data.pt"))
    path = root / "assets" / item["path"]
    digest = verify(path, item)
    raw = torch.load(path, map_location="cpu", weights_only=True, mmap=True)
    assert type(raw) is dict
    expected = (80, 441558, 1)
    for name in CHANNELS + [f"{a}_coordinate" for a in "xyz"]:
        assert type(raw[name]) is torch.Tensor and raw[name].dtype == torch.float32
        assert tuple(raw[name].shape) == expected
    ids = np.sort(np.random.default_rng(SEED).choice(expected[1], count, replace=False))
    positions = np.stack([raw[f"{a}_coordinate"][0, ids, 0].numpy() for a in "xyz"], axis=1)
    for axis, name in enumerate([f"{a}_coordinate" for a in "xyz"]):
        assert np.all(raw[name][:, ids, 0].numpy() == positions[None, :, axis])
    state = np.stack([raw[name][:, ids, 0].numpy() for name in CHANNELS], axis=2)
    assert np.isfinite(state).all() and np.isfinite(positions).all()
    assert len(np.unique(positions, axis=0)) == count
    # These are explicitly proximity edges, not recovered CFD mesh connectivity.
    _, nearest = cKDTree(positions.astype(np.float64)).query(positions, k=neighbors+1, workers=1)
    pairs = set()
    for i, neighbors_i in enumerate(nearest):
        for j in neighbors_i:
            if i != j:
                pairs.add((i, int(j))); pairs.add((int(j), i))
    edges = np.array(sorted(pairs), dtype=np.int64)
    # State scaling uses training INPUT frames only. Delta scaling uses training
    # transitions only. Held-out validation/test targets never fit statistics.
    mean = state[TRAIN].astype(np.float64).mean(axis=(0, 1))
    std = state[TRAIN].astype(np.float64).std(axis=(0, 1))
    training = TRAIN if formulation == "increment" else TRAIN[1:]
    delta = state[1:48].astype(np.float64)-state[:47].astype(np.float64)
    delta_mean = delta.mean(axis=(0, 1)); delta_std = delta.std(axis=(0, 1))
    output = state[np.array(training)+1].astype(np.float64)-state[training].astype(np.float64)
    if formulation == "second_difference":
        output -= state[training].astype(np.float64)-state[np.array(training)-1].astype(np.float64)
    output_mean = output.mean(axis=(0, 1)); output_std = output.std(axis=(0, 1))
    center = positions.astype(np.float64).mean(axis=0)
    length = np.ptp(positions.astype(np.float64), axis=0).max()
    assert np.all(std > 1e-12) and np.all(delta_std > 1e-12) and np.all(output_std > 1e-12) and length > 0
    normalizer = {"state_mean":mean.tolist(), "state_std":std.tolist(),
                  "increment_mean":delta_mean.tolist(), "increment_std":delta_std.tolist(),
                  "output_mean":output_mean.tolist(), "output_std":output_std.tolist(), "formulation":formulation,
                  "position_center":center.tolist(), "position_scale":float(length),
                  "fit_state_indices":TRAIN, "fit_transition_start_indices":training,
                  "convention":"population_std_f64_fit_then_f32_network"}
    return positions, state, edges, ids, normalizer, digest


def node_features(state, positions, index, norm, previous=None):
    normalized = (state.astype(np.float64)-norm["state_mean"])/norm["state_std"]
    xyz = (positions.astype(np.float64)-norm["position_center"])/norm["position_scale"]
    # Dimensionless ordinal basis only. This does not assign a cardiac period or
    # physical time origin to the source. An 80-index Fourier basis is explicit.
    ordinal = np.broadcast_to([index/79., math.sin(2*math.pi*index/80.), math.cos(2*math.pi*index/80.)], (len(state), 3))
    fields = [normalized, xyz, ordinal]
    if norm["formulation"] == "second_difference":
        if previous is None: raise ValueError("previous source frame required")
        fields.append((state.astype(np.float64)-previous.astype(np.float64)-norm["increment_mean"])/norm["increment_std"])
    return torch.from_numpy(np.concatenate(fields, axis=1).astype(np.float32))


def edge_features(positions, edges, norm):
    displacement = (positions[edges[:, 0]].astype(np.float64)-positions[edges[:, 1]].astype(np.float64))/norm["position_scale"]
    return torch.from_numpy(np.concatenate([displacement, np.linalg.norm(displacement, axis=1, keepdims=True)], axis=1).astype(np.float32))


class Mlp(torch.nn.Module):
    def __init__(self, input_width, hidden, output, normalized=True):
        super().__init__()
        self.layers = torch.nn.ModuleList([torch.nn.Linear(input_width, hidden),
                                          torch.nn.Linear(hidden, hidden), torch.nn.Linear(hidden, output)])
        self.norm = torch.nn.LayerNorm(output, eps=1e-5) if normalized else None

    def forward(self, value):
        for i, layer in enumerate(self.layers):
            value = layer(value)
            if i+1 < len(self.layers): value = torch.relu(value)
        return self.norm(value) if self.norm is not None else value

    def export(self):
        layers = [{"weight":matrix(layer.weight.detach().T.contiguous()), "bias":layer.bias.detach().tolist()} for layer in self.layers]
        norm = None if self.norm is None else {"weight":self.norm.weight.detach().tolist(), "bias":self.norm.bias.detach().tolist(), "epsilon":self.norm.eps}
        return {"layers":layers, "normalization":norm}


class Model(torch.nn.Module):
    def __init__(self, hidden, steps, input_width):
        super().__init__()
        self.hidden = hidden
        self.node_encoder = Mlp(input_width, hidden, hidden)
        self.edge_encoder = Mlp(4, hidden, hidden)
        self.edge_updates = torch.nn.ModuleList([Mlp(3*hidden, hidden, hidden) for _ in range(steps)])
        self.node_updates = torch.nn.ModuleList([Mlp(2*hidden, hidden, hidden) for _ in range(steps)])
        self.decoder = Mlp(hidden, hidden, 4, False)

    def forward(self, nodes, attributes, edges):
        nodes = self.node_encoder(nodes); latent_edges = self.edge_encoder(attributes)
        for edge_mlp, node_mlp in zip(self.edge_updates, self.node_updates, strict=True):
            delta = edge_mlp(torch.cat([nodes[edges[:, 0]], nodes[edges[:, 1]], latent_edges], dim=1))
            incoming = torch.zeros_like(nodes).index_add_(0, edges[:, 1], delta)
            nodes = nodes + node_mlp(torch.cat([nodes, incoming], dim=1))
            latent_edges = latent_edges + delta
        return self.decoder(nodes)

    def export(self):
        return {"schema":SCHEMA, "latent_width":self.hidden, "edge_names":["proximity"],
                "node_encoder":self.node_encoder.export(), "edge_encoders":[self.edge_encoder.export()],
                "processors":[{"edges":[e.export()], "nodes":n.export()} for e,n in zip(self.edge_updates,self.node_updates,strict=True)],
                "decoder":self.decoder.export()}


def summarize_errors(actual, truth, norm):
    error = actual.astype(np.float64)-truth.astype(np.float64)
    velocity = error[..., :3]
    pressure = error[..., 3]
    return {"velocity_vector_relative_l2":float(np.linalg.norm(velocity)/np.linalg.norm(truth[..., :3])),
            "velocity_component_rmse_source_units":float(np.sqrt(np.mean(velocity**2))),
            "pressure_rmse_source_units":float(np.sqrt(np.mean(pressure**2))),
            "pressure_max_absolute_error_source_units":float(np.max(np.abs(pressure))),
            "pressure_fluctuation_relative_l2":float(np.linalg.norm(pressure)/np.linalg.norm(truth[..., 3]-norm["state_mean"][3]))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("data/public-pulsatile-validation"))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--nodes", type=int, default=2048)
    parser.add_argument("--neighbors", type=int, default=6)
    parser.add_argument("--hidden", type=int, default=32)
    parser.add_argument("--processors", type=int, default=3)
    parser.add_argument("--steps", type=int, default=2000)
    parser.add_argument("--validate-every", type=int, default=100)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--formulation", choices=["increment", "second_difference"], default="second_difference")
    args = parser.parse_args()
    if not (128 <= args.nodes <= 8192 and 1 <= args.neighbors <= 16 and 8 <= args.hidden <= 64
            and 1 <= args.processors <= 8 and 1 <= args.steps <= 10000 and 1 <= args.threads <= 8
            and 1 <= args.validate_every <= args.steps):
        parser.error("research resource limits exceeded")
    args.output.mkdir(parents=True, exist_ok=False)
    started = time.monotonic()
    torch.set_num_threads(args.threads)
    torch.manual_seed(SEED)
    torch.use_deterministic_algorithms(True)
    positions, state, edges, ids, norm, digest = prepare(args.root,args.nodes,args.neighbors,args.formulation)
    training = norm["fit_transition_start_indices"]
    save_json(args.output/"normalization.json", norm)
    np.savez_compressed(args.output/"sample.npz",positions=positions,state=state,edges=edges,source_point_indices=ids)
    x = [node_features(state[i],positions,i,norm,state[max(0,i-1)]) for i in range(79)]
    baseline = [state[i].astype(np.float64) for i in range(79)]
    if args.formulation == "second_difference":
        baseline = [2*state[i].astype(np.float64)-state[max(0,i-1)].astype(np.float64) for i in range(79)]
    target = [torch.from_numpy(((state[i+1].astype(np.float64)-baseline[i]-norm["output_mean"])/norm["output_std"]).astype(np.float32)) for i in range(79)]
    attributes = edge_features(positions,edges,norm); index = torch.from_numpy(edges)
    model = Model(args.hidden,args.processors,x[0].shape[1])
    # The initial model exactly represents the declared baseline (up to f32
    # normalization). Learned corrections must improve validation selection.
    with torch.no_grad():
        model.decoder.layers[-1].weight.zero_()
        model.decoder.layers[-1].bias.copy_(torch.tensor(-np.array(norm["output_mean"])/norm["output_std"],dtype=torch.float32))
    optimizer = torch.optim.Adam(model.parameters(),lr=0.001)
    frame_generator = np.random.default_rng(SEED+1)
    config = {"schema":"hemo-pulsatile-research-training-v1", "dataset":"whding123/AneuG-Flow", "case":"stable_1",
              "dataset_revision":json.loads(MANIFEST.read_text())["revision"], "blood_sha256":digest,
              "script_sha256":sha(__file__), "manifest_sha256":sha(MANIFEST),
              "reference_equations_sha256":sha(Path(__file__).with_name("meshgraphnet_reference.py")),
              "seed":SEED, "node_count":len(positions), "edge_count":len(edges), "channels":CHANNELS,
              "features":["normalized_current_u_v_w_pressure", "centered_scaled_xyz", "index_over_79_sin_cos_index_over_80"] + (["normalized_current_minus_previous_state"] if args.formulation == "second_difference" else []),
              "training_transitions":training,"validation_transitions":VALIDATION,"test_transitions":TEST,
              "split_unit":"contiguous transition start indices on the SAME sampled geometry; NOT independent anatomy",
              "target":"normalized source-unit " + args.formulation + ", not a physical time derivative",
              "test_partitions_previously_inspected":True,
              "evaluation_scope":"Development evaluation after the first-fit failure; test indices are reused, not fresh holdout evidence.",
              "edge_construction":"symmetric k-nearest sampled points; NOT original CFD connectivity",
              "pressure_reference":"unaltered publisher absolute_pressure; mean subtraction is statistical normalization only",
              "physical_time_metadata_resolved":False,"si_mapping_verified":False,
              "clinical_validation":False,"arbitrary_boundary_condition_support":False,
              "optimizer":{"name":"Adam","learning_rate":0.001,"gradient_norm_clip":1.0},
              "settings":{k:str(v) if isinstance(v,Path) else v for k,v in vars(args).items()},
              "python":platform.python_version(),"numpy":np.__version__,"torch":torch.__version__,
              "parameters":sum(p.numel() for p in model.parameters())}
    save_json(args.output/"training-config.json",config)
    print(json.dumps({"event":"prepared","nodes":len(positions),"edges":len(edges),"parameters":config["parameters"]}),flush=True)

    def validation_loss():
        model.eval()
        with torch.no_grad():
            return float(np.mean([torch.nn.functional.mse_loss(model(x[i],attributes,index),target[i]).item() for i in VALIDATION]))

    history=[];best_loss=validation_loss();best_step=0;best=copy.deepcopy(model.state_dict())
    history.append({"step":0,"validation_normalized_increment_mse":best_loss,"elapsed_seconds":time.monotonic()-started})
    print(json.dumps(history[-1]),flush=True)
    for step in range(1,args.steps+1):
        model.train();i=int(frame_generator.choice(training))
        optimizer.zero_grad(set_to_none=True)
        prediction=model(x[i],attributes,index)
        loss=torch.nn.functional.mse_loss(prediction,target[i])
        if not torch.isfinite(loss):raise FloatingPointError("nonfinite training loss")
        loss.backward();torch.nn.utils.clip_grad_norm_(model.parameters(),1.0,error_if_nonfinite=True);optimizer.step()
        if step%args.validate_every==0 or step==args.steps:
            val=validation_loss()
            history.append({"step":step,"training_frame":i,"training_normalized_output_mse":loss.item(),
                            "validation_normalized_increment_mse":val,"elapsed_seconds":time.monotonic()-started})
            print(json.dumps(history[-1]),flush=True)
            if val<best_loss:best_loss=val;best_step=step;best=copy.deepcopy(model.state_dict())
            # JSON progress is inspectable while training; model selection uses
            # validation only. Held-out test targets are evaluated once below.
            (args.output/"training-progress.json").write_text(json.dumps(history,indent=2)+"\n")
    model.load_state_dict(best);model.eval()
    exported=model.export();save_json(args.output/"model.json",exported)

    def decode_output(prediction):
        return prediction.numpy().astype(np.float64)*norm["output_std"]+norm["output_mean"]

    with torch.inference_mode():
        predicted=np.stack([baseline[i]+decode_output(model(x[i],attributes,index)) for i in TEST])
        true=state[np.array(TEST)+1].astype(np.float64)
        persistence=state[TEST].astype(np.float64)
        rollout=[];current=state[TEST[0]].astype(np.float64);previous=state[TEST[0]-1].astype(np.float64)
        for i in TEST:
            correction=decode_output(model(node_features(current,positions,i,norm,previous),attributes,index))
            following=(2*current-previous if args.formulation == "second_difference" else current)+correction
            previous,current=current,following
            if not np.isfinite(current).all():raise FloatingPointError("nonfinite rollout")
            rollout.append(current.copy())
    rollout=np.stack(rollout)
    np.savez_compressed(args.output/"test-predictions.npz",transition_start_indices=np.array(TEST),
                        truth=true,teacher_forced_prediction=predicted,rollout_prediction=rollout)
    report={"schema":"hemo-pulsatile-research-evaluation-v1","selected_step":best_step,"selection_validation_loss":best_loss,
            "training_updated_weights":best_step>0,"test_access":"reused development frames; evaluated after validation-only selection",
            "test_transition_count":len(TEST),"same_geometry":True,"independent_patient_validation":False,
            "one_step":summarize_errors(predicted,true,norm),"one_step_persistence":summarize_errors(persistence,true,norm),
            "one_step_linear_extrapolation":summarize_errors(2*state[TEST].astype(np.float64)-state[np.array(TEST)-1].astype(np.float64),true,norm),
            "rollout":summarize_errors(rollout,true,norm),
            "rollout_persistence":summarize_errors(np.broadcast_to(state[TEST[0]],true.shape),true,norm),
            "rollout_linear_extrapolation":summarize_errors(state[TEST[0]].astype(np.float64)+np.arange(1,len(TEST)+1)[:,None,None]*(state[TEST[0]].astype(np.float64)-state[TEST[0]-1].astype(np.float64)),true,norm),
            "per_frame_rollout":[{"target_snapshot_index":i+1,**summarize_errors(rollout[j],true[j],norm)} for j,i in enumerate(TEST)],
            "wall_seconds":time.monotonic()-started,"model_sha256":sha(args.output/"model.json"),
            "sample_sha256":sha(args.output/"sample.npz"),"normalization_sha256":sha(args.output/"normalization.json"),
            "training_config_sha256":sha(args.output/"training-config.json"),"full_system_complete":False}
    save_json(args.output/"evaluation.json",report)

    # A frozen held-out input and all-stage reference make the trained export
    # independently executable by the existing native Rust core.
    reference=args.output/"native-reference";reference.mkdir()
    graph={"schema":SCHEMA,"nodes":matrix(x[TEST[0]]),
           "edge_sets":[{"name":"proximity","edges":edges.tolist(),"features":matrix(attributes)}]}
    save_json(reference/"graph.json",graph);save_json(reference/"model.json",exported)
    stages=[]
    def emit(stage,value):
        name=f"stage-{len(stages):02}.f32";payload=value.numpy().astype('<f4').tobytes()
        (reference/name).write_bytes(payload)
        stages.append({"stage":stage,"file":name,"shape":list(value.shape),"sha256":hashlib.sha256(payload).hexdigest()})
    evaluate(exported,graph,emit)
    with torch.inference_mode():
        direct=model(x[TEST[0]],attributes,index).numpy()
    ref=np.fromfile(reference/stages[-1]["file"],dtype='<f4').reshape(direct.shape)
    assert np.array_equal(direct,ref), 'export differs from selected trained model'
    save_json(reference/"reference.json",{"schema":SCHEMA,"kind":"trained_pinned_aneug_source_unit_research" if best_step>0 else "pinned_aneug_research_selected_untrained_baseline",
              "nodes":len(positions),"edges":[len(edges)],"trace":stages,
              "training_config_sha256":report["training_config_sha256"],"evaluation_sha256":sha(args.output/"evaluation.json"),
              "model_sha256":report["model_sha256"],"snapshot_index":TEST[0]})
    print(json.dumps({"event":"complete","selected_step":best_step,"one_step":report["one_step"],
                      "linear_extrapolation":report["one_step_linear_extrapolation"],"rollout":report["rollout"],
                      "rollout_linear_extrapolation":report["rollout_linear_extrapolation"],"seconds":report["wall_seconds"]}),flush=True)


if __name__ == "__main__":
    main()
