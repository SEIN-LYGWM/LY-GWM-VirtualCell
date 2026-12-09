"""Explicit command-line prediction or reproduction of the development benchmark."""
import argparse
import csv
import json
from pathlib import Path


def write_json(path, value):
    with Path(path).open('x', encoding='utf-8') as stream:
        json.dump(value, stream, ensure_ascii=False, indent=2, allow_nan=False)
        stream.write('\n')


def main():
    parser = argparse.ArgumentParser(description='LY-GWM A54924h exploratory fixed-weight inference')
    commands = parser.add_subparsers(dest='command', required=True)
    for command in ('predict', 'benchmark'):
        sub = commands.add_parser(command)
        sub.add_argument('--model', '--model-dir', dest='model', type=Path, required=True)
        sub.add_argument('--input', type=Path, required=True)
        sub.add_argument('--output', type=Path, required=True, help='A new output directory')
        sub.add_argument('--device', default='cuda', help='cuda by default; cpu needs separate runtime validation')
        if command == 'benchmark':
            sub.add_argument('--batch-size', type=int, default=32)
    args = parser.parse_args()
    from .infer import InferenceModel, evaluate_development, sha256_file
    model = InferenceModel(args.model, device=args.device)
    args.output.mkdir(parents=True, exist_ok=False)
    if args.command == 'predict':
        payload = json.loads(args.input.read_text(encoding='utf-8'))
        result = model.predict(payload)
        with (args.output / 'prediction.csv').open('x', newline='', encoding='utf-8') as stream:
            writer = csv.writer(stream)
            writer.writerow(['gene_id', 'control_log1p_cpm', 'predicted_delta', 'predicted_expression'])
            writer.writerows(zip(result['gene_ids'], result['control_log1p_cpm'],
                result['predicted_delta'], result['predicted_expression']))
        write_json(args.output / 'metadata.json', result['metadata'])
        print(json.dumps({'status': 'EXPLORATORY_PREDICTION_COMPLETED',
            'version': result['metadata']['release_version'], 'genes': len(result['gene_ids'])}))
        return
    import numpy as np
    if args.batch_size < 1:
        raise ValueError('Batch size must be positive')
    benchmark_path = args.input.resolve()
    expected_path = model.root / 'benchmark/development.npz'
    if benchmark_path != expected_path.resolve() or 'benchmark/development.npz' not in model.manifest['assets']:
        raise ValueError('Benchmark must be the hash-bound release benchmark/development.npz')
    expected_keys = {'features', 'control_raw', 'observed_delta', 'compound', 'sample_id',
        'dose_nM', 'released_expected_delta'}
    with np.load(benchmark_path, allow_pickle=False) as archive:
        if set(archive.files) != expected_keys:
            raise ValueError('Development benchmark fields differ')
        arrays = {key: archive[key].copy() for key in archive.files}
    if (any(a.dtype.hasobject for a in arrays.values()) or arrays['features'].shape != (220, 2514)
            or arrays['control_raw'].shape != (220, 2000)
            or arrays['observed_delta'].shape != (220, 2000)
            or arrays['released_expected_delta'].shape != (220, 2000)
            or arrays['compound'].shape != (220,) or len(set(arrays['compound'].astype(str))) != 28
            or arrays['sample_id'].shape != (220,) or len(set(arrays['sample_id'].astype(str))) != 220
            or arrays['dose_nM'].shape != (220,)):
        raise ValueError('Frozen 28-compound / 220-well benchmark coverage differs')
    chunks = []
    for start in range(0, 220, args.batch_size):
        end = start + args.batch_size
        chunks.append(model.predict_features(arrays['features'][start:end], arrays['control_raw'][start:end])[0])
    prediction = np.concatenate(chunks)
    # This is the fixed engineering replay tolerance, not a scientific acceptance threshold.
    np.testing.assert_allclose(prediction, arrays['released_expected_delta'], atol=1e-6, rtol=0)
    metrics = evaluate_development(prediction, arrays['observed_delta'], arrays['compound'])
    report = model.metadata()
    report.update({'status': 'DEVELOPMENT_BENCHMARK_REPLAY_COMPLETED',
        'metrics': metrics, 'benchmark_sha256': sha256_file(benchmark_path),
        'max_absolute_replay_difference': float(np.max(np.abs(prediction - arrays['released_expected_delta']))),
        'replay_atol': 1e-6, 'replay_rtol': 0, 'batch_size': args.batch_size,
        'interpretation': 'Already-used development data; this replay is not independent validation.'})
    with (args.output / 'predictions.npz').open('xb') as stream:
        np.savez_compressed(stream, gene_ids=np.asarray(model.genes),
            sample_id=arrays['sample_id'], compound=arrays['compound'], predicted_delta=prediction)
    write_json(args.output / 'report.json', report)
    print(json.dumps({'status': report['status'], 'rmse': metrics['rmse'],
        'compounds': metrics['compounds'], 'wells': metrics['wells']}))


if __name__ == '__main__':
    main()
