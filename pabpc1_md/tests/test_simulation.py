import unittest
from pabpc1_md.simulation import production_steps, mdp_text, fingerprint, checkpoint_step, verify_restart_identity, render_index


class SimulationTests(unittest.TestCase):
    def test_pressure_equilibration_scales_restraint_reference_coordinates(self):
        npt = mdp_text('npt', 100, 12345)
        self.assertIn('pcoupl = C-rescale', npt)
        self.assertIn('define = -DWEAK', npt)
        self.assertIn('refcoord-scaling = all', npt)

    def test_100_ns_uses_2_fs(self):
        self.assertEqual(production_steps(100), 50_000_000)
        with self.assertRaises(ValueError):
            production_steps(0)

    def test_heating_and_production_are_distinct(self):
        heating = mdp_text('heat', 100, 12345)
        self.assertIn('annealing-temp = 0 310.15', heating)
        self.assertIn('gen-seed = 12345', heating)
        self.assertIn('nsteps = 25000', heating)
        production = mdp_text('production', 100, 12345)
        self.assertIn('nsteps = 50000000', production)
        self.assertIn('ref-t = 310.15', production)
        self.assertIn('pcoupl = C-rescale', production)
        self.assertIn('continuation = yes', production)

    def test_fingerprint_changes_when_simulation_inputs_change(self):
        self.assertEqual(fingerprint({'seed': 3}, 'aa'), fingerprint({'seed': 3}, 'aa'))
        self.assertNotEqual(fingerprint({'seed': 3}, 'aa'), fingerprint({'seed': 4}, 'aa'))
        self.assertNotEqual(fingerprint({'seed': 3}, 'aa'), fingerprint({'seed': 3}, 'bb'))

    def test_checkpoint_step_requires_an_unambiguous_step(self):
        self.assertEqual(checkpoint_step('header\n    step = 12345\nfooter'), 12345)
        with self.assertRaises(ValueError):
            checkpoint_step('header without step')
        with self.assertRaises(ValueError):
            checkpoint_step('step = 1\nstep = 2')

    def test_restart_identity_rejects_changed_input(self):
        verify_restart_identity('abc', 'abc')
        with self.assertRaises(ValueError):
            verify_restart_identity('abc', 'def')

    def test_index_groups_are_disjoint_and_cover_the_complex(self):
        rendered = render_index([1, 2], [3, 4], 6, interface=[2,3])
        self.assertIn('[ RNA ]\n1 2\n', rendered)
        self.assertIn('[ Protein ]\n3 4\n', rendered)
        self.assertIn('[ Complex ]\n1 2 3 4\n', rendered)
        self.assertIn('[ Interface ]\n2 3\n', rendered)
        with self.assertRaises(ValueError):
            render_index([1, 2], [2, 3], 6)
        with self.assertRaises(ValueError):
            render_index([1, 2], [3, 4], 6, interface=[1,2])
