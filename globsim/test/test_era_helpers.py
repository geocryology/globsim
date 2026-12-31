import unittest
from datetime import datetime
from pathlib import Path
from tempfile import TemporaryDirectory

from globsim.download.era5_monthly import ERA5MonthlyDownload
from globsim.download.era_helpers import make_monthly_chunks, era5_pressure_levels


class TestMakeMonthlyChunks(unittest.TestCase):

    def setUp(self) -> None:
        self.same_year_12_mo = make_monthly_chunks(datetime(2000, 1, 1), datetime(2000, 12, 31))
        self.partial_start = make_monthly_chunks(datetime(2000, 1, 29), datetime(2010, 12, 31))
        self.partial_end = make_monthly_chunks(datetime(2000, 1, 1), datetime(2004, 6, 15))

    def test_same_year(self):
        self.assertEqual(12, len(self.same_year_12_mo))

    def test_start_dates(self):
        self.assertEqual(3, len(self.partial_start[0]['day']))

    def test_end_dates(self):
        self.assertEqual(15, len(self.partial_end[-1]['day']))

    def test_same_month(self):
        chunks = make_monthly_chunks(datetime(2024, 2, 27), datetime(2024, 2, 29))
        self.assertEqual([chunk['day'] for chunk in chunks], [['27', '28', '29']])

    def test_single_day(self):
        chunks = make_monthly_chunks(datetime(2024, 1, 7), datetime(2024, 1, 7))
        self.assertEqual([chunk['day'] for chunk in chunks], ['07'])

    def test_correct_number_months(self):
        self.assertEqual(12, len(self.same_year_12_mo))
        self.assertEqual(10 * 12 + 12, len(self.partial_start))
        self.assertEqual(4 * 12 + 6, len(self.partial_end))


class TestMonthlyRequests(unittest.TestCase):

    def test_partial_month_outputs(self):
        with TemporaryDirectory() as directory:
            config = Path(directory, 'download.toml')
            config.write_text(f"""[download]
project_directory = '{Path(directory).as_posix()}'
beg = '2024/02/27'
end = '2024/02/29'
bbN = 50
bbS = 45
bbW = 5
bbE = 10
ele_min = 0
ele_max = 1000
variables = ['air_temperature']
""")
            download = ERA5MonthlyDownload(config)
            _, pressure, single = download.list_requests()
            self.assertEqual(pressure.output_file.name, 'era5_re_repl_20240227_to_20240229.grib')
            self.assertEqual(single.output_file.name, 'era5_re_resl_20240227_to_20240229.grib')

            Path(download.directory, 'era5_pl_20240227_to_20240229.nc').touch()
            self.assertEqual(len(download.list_requests()), 2)
            Path(download.directory, 'era5_re_resl_20240227_to_20240229.nc').touch()
            self.assertEqual(len(download.list_requests()), 1)


class TestMakeEra5PressureLevels(unittest.TestCase):

    def test_increasing(self):
        self.assertGreater(len(era5_pressure_levels(0, 5000)), len(era5_pressure_levels(0,2000)))
        self.assertGreater(len(era5_pressure_levels(0, 5000)), len(era5_pressure_levels(3000,5000)))