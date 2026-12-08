"""Regression for physical capture IDs in persisted browser source rows."""
from pathlib import Path
import shutil
import subprocess
import unittest


ROOT = Path(__file__).resolve().parents[1]


@unittest.skipUnless(shutil.which("node"), "Node.js is needed to exercise the browser's JavaScript")
class SourceBindingTests(unittest.TestCase):
    def test_capture_identity_and_legacy_recovery(self):
        script = r"""
const assert = require('node:assert/strict');
const fs = require('node:fs');
const vm = require('node:vm');
const context = vm.createContext({document:{addEventListener(){}}, qcReference:()=> 'none', assert});
vm.runInContext(fs.readFileSync('web/stage-inputs.js','utf8'), context);
vm.runInContext(`
  const S={tool:'merge',step:2,draft:{libraries:[]}};
  const bind=(...rows)=>addStageLibraries({libraries:rows},2);
  const selected=()=>scientificLibraries(stageLibraries()).map(l=>l.id);
  const raw={id:'A',kind:'raw',path:'raw.mtx',filtered_path:'candidate.h5'};
  const candidate={id:'A',kind:'matrix',path:'candidate.h5',qc_tsv:'qc.tsv'};
  const literal={id:'A-2',kind:'matrix',path:'candidate.h5',qc_tsv:'qc.tsv'};
  const legacy={...candidate,id:'A-2'};
  S.draft.libraries=[{...raw}, legacy];
  assert.throws(()=>scientificLibraries([legacy]),/确认物理捕获/);
  bind(candidate);
  assert.equal(S.draft.libraries.length,2);
  assert.equal(legacy.id,'A-2');
  assert.deepEqual(selected(),['A']);
  bind(literal);
  assert.equal(S.draft.libraries.length,3);
  assert.deepEqual(selected(),['A','A-2']);
  assert.equal(S.draft.libraries[2].id,'A-2-2');
  const second={...candidate,qc_tsv:'revised.tsv'};
  bind(second);
  assert.deepEqual(new Set(selected()),new Set(['A','A-2']));
  assert.throws(()=>scientificLibraries([legacy,S.draft.libraries.at(-1)]),/同一捕获/);
  const before=JSON.stringify(S.draft);
  assert.throws(()=>bind(candidate,second),/同一捕获/);
  assert.equal(JSON.stringify(S.draft),before);
  S.draft={libraries:[{...literal}]};
  bind(candidate);
  assert.equal(captureId(S.draft.libraries[0]),'A-2');
  assert.equal(S.draft.libraries.length,2);
  assert.equal('capture_id' in scientificLibraries(S.draft.libraries)[1],false);
`,context);
"""
        subprocess.run([shutil.which("node"), "-e", script], cwd=ROOT, check=True)
