import unittest
from pabpc1_resilient_notebooks.driver import run_until_pause

class DriverTests(unittest.TestCase):
 def test_continues_scheduled_checkpoints_until_all_cases_are_complete(self):
  states=[[{'id':'a','status':'interrupted','detail':'production'},{'id':'b','status':'not_started','detail':''}],
          [{'id':'a','status':'complete','detail':''},{'id':'b','status':'interrupted','detail':'production'}],
          [{'id':'a','status':'complete','detail':''},{'id':'b','status':'complete','detail':''}]]
  calls=[]
  def run():calls.append(1);return states[len(calls)-1]
  result=run_until_pause(run,max_calls=4)
  self.assertEqual(len(calls),3);self.assertTrue(all(x['status']=='complete' for x in result))
 def test_does_not_repeat_a_case_after_a_recorded_failure(self):
  calls=[];state=[{'id':'a','status':'failed','detail':'missing file'},{'id':'b','status':'interrupted','detail':'production'}]
  def run():calls.append(1);return state
  self.assertEqual(run_until_pause(run,max_calls=4),state);self.assertEqual(len(calls),1)
 def test_respects_call_limit_and_does_not_treat_interrupted_as_complete(self):
  calls=[];state=[{'id':'a','status':'interrupted','detail':'production'}]
  def run():calls.append(1);return state
  self.assertEqual(run_until_pause(run,max_calls=2),state);self.assertEqual(len(calls),2)
 def test_rejects_invalid_or_unprogressed_status(self):
  for state in ([],[{'id':'a','status':'not_started','detail':''}],[{'id':'a','status':'weird','detail':''}]):
   with self.subTest(state=state),self.assertRaises(ValueError):run_until_pause(lambda:state,max_calls=2)
