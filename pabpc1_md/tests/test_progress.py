import contextlib,io,sys,tempfile,threading,unittest
from pathlib import Path
from pabpc1_md import simulation

class ProgressTests(unittest.TestCase):
    def test_progress_is_visible_before_child_process_exits(self):
        with tempfile.TemporaryDirectory() as tmp:
            seen=threading.Event();errors=[]
            class Output(io.StringIO):
                def write(self, text):
                    if 'npt: step' in text:seen.set()
                    return super().write(text)
            def run():
                try:
                    simulation._progress_command([sys.executable,'-u','-c',
                        "import time; print('step 1',flush=True); time.sleep(1.5)"],
                        Path(tmp),Path(tmp)/'live.log','npt',10,interval_seconds=0)
                except Exception as exc:errors.append(exc)
            t=threading.Thread(target=run)
            with contextlib.redirect_stdout(Output()):
                t.start()
                try:
                    self.assertTrue(seen.wait(1.0),'No progress was emitted while process ran')
                    self.assertTrue(t.is_alive())
                finally:t.join(5)
            self.assertFalse(errors)

    def test_progress_streams_carriage_return_updates_and_saves_the_log(self):
        with tempfile.TemporaryDirectory() as tmp:
            log=Path(tmp)/'mdrun.log';out=io.StringIO()
            cmd=[sys.executable,'-u','-c',"import sys,time; sys.stdout.write('step 10, remaining 9 s\\r'); sys.stdout.flush(); time.sleep(.02); print('step 50, remaining 4 s'); print('done')"]
            fn=getattr(simulation,'_progress_command',None)
            self.assertTrue(callable(fn),'A live progress runner is required')
            with contextlib.redirect_stdout(out):fn(cmd,Path(tmp),log,'production',100,interval_seconds=0)
            self.assertIn('10.0%',out.getvalue());self.assertIn('50.0%',out.getvalue())
            self.assertIn('step 10',log.read_text());self.assertIn('done',log.read_text())
    def test_failure_retains_log_and_is_not_reported_as_complete(self):
        with tempfile.TemporaryDirectory() as tmp:
            log=Path(tmp)/'failure.log';fn=getattr(simulation,'_progress_command',None)
            self.assertTrue(callable(fn))
            with self.assertRaises(RuntimeError):
                fn([sys.executable,'-u','-c',"print('fatal detail'); raise SystemExit(2)"],Path(tmp),log,'npt',100,interval_seconds=0)
            self.assertIn('fatal detail',log.read_text())
    def test_minimization_does_not_report_misleading_percentage(self):
        with tempfile.TemporaryDirectory() as tmp:
            log=Path(tmp)/'min.log';out=io.StringIO();fn=getattr(simulation,'_progress_command',None)
            self.assertTrue(callable(fn))
            with contextlib.redirect_stdout(out):
                fn([sys.executable,'-u','-c',"print('step 50')"],Path(tmp),log,'min_free',5000,interval_seconds=0)
            self.assertIn('step 50',out.getvalue());self.assertNotIn('%',out.getvalue())
