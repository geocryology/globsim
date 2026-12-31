import unittest

from globsim.download.GenericDownload import GenericDownload
from globsim.download.jra_dict_formatters import JRAformatter, getPressureLevels


class TestPressureLevels(unittest.TestCase):

    def test_sea_level(self):
        self.assertEqual(getPressureLevels(JRAformatter.VALID_LEVELS, 0, 0), [975, 1000])

    def test_single_high_station(self):
        # At 5000 m the pressure is about 560 hPa, between two JRA levels.
        self.assertEqual(getPressureLevels(JRAformatter.VALID_LEVELS, 5000, 5000), [550, 600])

    def test_buffer_at_both_ends(self):
        # 1000 to 2000 m spans roughly 900 to 799 hPa before the 55 hPa buffer.
        self.assertEqual(getPressureLevels(JRAformatter.VALID_LEVELS, 1000, 2000),
                         [750, 775, 800, 825, 850, 875, 900, 925, 950])

    def test_generic_request_preserves_order_and_separator(self):
        levels = [1000, 950, 900, 850, 800, 750, 700]
        self.assertEqual(GenericDownload.getPressureLevels(elevations=levels, min=1000, max=2000),
                         "950/900/850/800/750")
