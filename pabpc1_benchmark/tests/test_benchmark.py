import csv, hashlib, json, tempfile, unittest, zipfile
from pathlib import Path
from unittest.mock import patch
from types import SimpleNamespace
from openpyxl import Workbook
from pabpc1_md.tests.test_manifest import synthetic_pdb
from pabpc1_benchmark.workflow import read_benchmark, aggregate_benchmark, summarize_group_rows, prepare_benchmark_run, analyze_benchmark

class BenchmarkTests(unittest.TestCase):
 def setUp(self):
  self.t=tempfile.TemporaryDirectory();self.addCleanup(self.t.cleanup);self.root=Path(self.t.name)
  self.book=self.root/'panel.xlsx';self.archive=self.root/'pdbs.zip'
  rows=[('au','AU gene','A/AU','U'*14+'G'+'A'*15),('cg','CG gene','C/G','C'*14+'G'+'A'*15),('all','base','all-A control','A'*30)]
  w=Workbook();s=w.active;s.title='Scores';s.append(['id','gene','pas','group','sequence'])
  with zipfile.ZipFile(self.archive,'w') as z:
   for cid,gene,group,seq in rows:
    s.append([cid,gene,None,group,seq]);z.writestr('structures/'+cid+'.pdb',synthetic_pdb(seq))
  w.save(self.book)

 def test_selects_matching_sequences_and_preserves_control_group(self):
  cases,mapping=read_benchmark(self.book,self.archive)
  self.assertEqual(len(cases),3);self.assertEqual(len(mapping),3)
  self.assertEqual(next(c for c in cases if c['id']=='all')['group'],'all-A control')
  self.assertTrue(all(c['kind']=='unmodified' and c['positions']==[] and c['parent_id']==c['id'] for c in cases))
  with zipfile.ZipFile(self.archive) as z:self.assertEqual(cases[0]['pdb_sha256'],hashlib.sha256(z.read(mapping[cases[0]['id']]['member'])).hexdigest())

 def test_rejects_duplicate_sequence_or_unmatched_structure(self):
  w=Workbook();s=w.active;s.title='Scores';s.append(['id','gene','pas','group','sequence']);s.append(['a','x',None,'A/AU','U'*14+'G'+'A'*15]);s.append(['b','y',None,'C/G','U'*14+'G'+'A'*15]);w.save(self.book)
  with self.assertRaisesRegex(ValueError,'sequence'):read_benchmark(self.book,self.archive)

 def test_rejects_duplicate_or_unmatched_pdbs(self):
  with zipfile.ZipFile(self.archive,'a') as z:z.writestr('duplicate.pdb',synthetic_pdb('U'*14+'G'+'A'*15))
  with self.assertRaisesRegex(ValueError,'More than one PDB'):read_benchmark(self.book,self.archive)

 def test_restart_does_not_mix_changed_archive(self):
  run=self.root/'replica_1'
  with patch('pabpc1_md.batch._versions',return_value={'gromacs':'test','gromacs_gpu':'CUDA'}):
   prepare_benchmark_run(run,self.book,self.archive,1,1.0)
   prepare_benchmark_run(run,self.book,self.archive,1,1.0)
   with zipfile.ZipFile(self.archive,'a') as z:z.writestr('note.txt','changed ZIP bytes')
   with self.assertRaisesRegex(ValueError,'Cannot resume'):prepare_benchmark_run(run,self.book,self.archive,1,1.0)

 def test_restart_rejects_tampered_case_index(self):
  run=self.root/'replica_1'
  with patch('pabpc1_md.batch._versions',return_value={'gromacs':'test','gromacs_gpu':'CUDA'}):
   prepare_benchmark_run(run,self.book,self.archive,1,1.0)
   path=run/'run.json';meta=json.loads(path.read_text());meta['cases'][0]['group']='C/G';path.write_text(json.dumps(meta))
   with self.assertRaisesRegex(ValueError,'metadata'):prepare_benchmark_run(run,self.book,self.archive,1,1.0)

 def test_scoring_rejects_changed_input_before_running_scorer(self):
  run=self.root/'replica_1'
  with patch('pabpc1_md.batch._versions',return_value={'gromacs':'test','gromacs_gpu':'CUDA'}):prepare_benchmark_run(run,self.book,self.archive,1,1.0)
  with zipfile.ZipFile(self.archive,'a') as z:z.writestr('note.txt','changed ZIP bytes')
  with self.assertRaisesRegex(ValueError,'inputs differ'):analyze_benchmark(run,self.book,self.archive)

 def test_failed_md_cases_are_not_scored_and_remain_in_output(self):
  run=self.root/'replica_1';versions={'gromacs':'test','gromacs_gpu':'CUDA'}
  with patch('pabpc1_md.batch._versions',return_value=versions):cases,_=prepare_benchmark_run(run,self.book,self.archive,1,1.0)
  (run/'run_status.json').write_text(json.dumps([{'id':c['id'],'status':'failed'} for c in cases]))
  with patch('pabpc1_md.batch._versions',return_value=versions), patch('pabpc1_benchmark.workflow.subprocess.run',return_value=SimpleNamespace(stdout='test')), patch('pabpc1_benchmark.workflow.analyze_case') as scorer:
   results=analyze_benchmark(run,self.book,self.archive)
  self.assertEqual([r['status'] for r in results],['failed']*3);scorer.assert_not_called()
  with (run/'benchmark_mmpbsa_summary.csv').open() as f:rows=list(csv.DictReader(f))
  self.assertEqual(len(rows),3);self.assertTrue(all(r['mean_kcal_mol']=='' for r in rows))

 def test_descriptive_group_summary_excludes_unscored_cases(self):
  rows=[{'group':'A/AU','status':'scored','mean_kcal_mol':-5.0},{'group':'A/AU','status':'failed','mean_kcal_mol':''},{'group':'C/G','status':'scored','mean_kcal_mol':-3.0},{'group':'all-A control','status':'scored','mean_kcal_mol':-2.0}]
  out=summarize_group_rows(rows);self.assertEqual(out['A/AU']['n_scored'],1);self.assertEqual(out['A/AU']['mean_kcal_mol'],-5.0);self.assertEqual(out['all-A control']['n_scored'],1)

 def test_aggregation_reports_absolute_scores_not_self_differences(self):
  rows=[{'id':'au','gene':'A','group':'A/AU','status':'scored','mean_kcal_mol':'-5'}, {'id':'cg','gene':'C','group':'C/G','status':'failed','mean_kcal_mol':''}]
  from pabpc1_benchmark.workflow import combine_benchmark_replicas
  result=combine_benchmark_replicas([rows,rows,[]]);a=next(x for x in result if x['id']=='au');c=next(x for x in result if x['id']=='cg')
  self.assertEqual(a['mean_score_kcal_mol'],-5.0);self.assertEqual(a['n_replicates'],2);self.assertFalse(a['complete_3_replicates']);self.assertEqual(c['n_replicates'],0)

 def test_aggregation_writes_replicates_and_separate_groups(self):
  for i,v in [(1,-5.0),(2,-7.0)]:
   path=self.root/f'replica_{i}';path.mkdir();metadata={'workflow':'unmodified-benchmark-v1','replica':i,'production_ns':1.0,'workbook_sha256':'w','pdb_zip_sha256':'z','code_sha256':'c','software_versions':{'gmx':'same'},'gpu_required':True}
   (path/'run.json').write_text(json.dumps(metadata));(path/'mmpbsa_protocol.json').write_text(json.dumps({'model':'same'}))
   with (path/'benchmark_mmpbsa_summary.csv').open('w',newline='') as f:
    writer=csv.DictWriter(f,fieldnames=['id','gene','group','status','mean_kcal_mol']);writer.writeheader();writer.writerow({'id':'a','gene':'gene','group':'A/AU','status':'scored','mean_kcal_mol':v})
  rows=aggregate_benchmark(self.root);self.assertEqual(rows[0]['mean_score_kcal_mol'],-6.0);self.assertEqual(rows[0]['n_replicates'],2)
  self.assertTrue((self.root/'benchmark_results.xlsx').is_file())

if __name__=='__main__':unittest.main()
