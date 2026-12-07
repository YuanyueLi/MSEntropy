import numpy as np
import unittest
import tempfile
from ms_entropy import DynamicEntropySearch, FlashEntropySearchCoreForDynamicIndexing, clean_spectrum


class TestFlashEntropySearchWithCpu(unittest.TestCase):
    def setUp(self):
        path_test = tempfile.mkdtemp()
        spectral_library = [
            {"id": "Demo spectrum 1", "precursor_mz": 150.0, "peaks": np.array([[100.0, 1.0], [101.0, 1.0], [102.0, 1.0], [103.0, 1.0]], dtype=np.float32)},
            {
                "id": "Demo spectrum 2",
                "precursor_mz": 220.0,
                "peaks": np.array([[200.0, 1.0], [101.0, 1.0], [202.0, 1.0], [204.0, 1.0], [205.0, 1.0]], dtype=np.float32),
            },
            {
                "id": "Demo spectrum 3",
                "precursor_mz": 250.0,
                "peaks": np.array([[100.0, 1.0], [201.0, 1.0], [202.0, 1.0], [104.0, 1.0], [105.0, 1.0]], dtype=np.float32),
            },
            {"id": "Demo spectrum 4", "precursor_mz": 350.0, "peaks": [[100.0, 1.0], [101.0, 1.0], [302.0, 1.0], [104.0, 1.0], [105.0, 1.0]]},
        ]
        query_spectrum = {"precursor_mz": 150.0, "peaks": np.array([[100.0, 1.0], [101.0, 1.0], [102.0, 1.0], [103.0, 1.0]], dtype=np.float32)}

        for spec in spectral_library:
            # Clean the peaks
            spec["peaks"] = clean_spectrum(
                peaks=spec["peaks"],
                max_mz=spec["precursor_mz"],
                noise_threshold=0.01,
                min_ms2_difference_in_da=0.02,
            )

        self.flash_entropy = FlashEntropySearchCoreForDynamicIndexing(path_data=path_test)
        self.flash_entropy.build_index(spectral_library)
        query_spectrum["peaks"] = clean_spectrum(max_mz=query_spectrum["precursor_mz"], peaks=query_spectrum["peaks"])
        self.query_spectrum = query_spectrum
        self.spectral_library = spectral_library

    def test_read_and_write(self):
        self.flash_entropy.write()
        self.flash_entropy.read()

    def test_hybrid_search(self):
        similarity = self.flash_entropy.search_hybrid(
            precursor_mz=self.query_spectrum["precursor_mz"], peaks=self.query_spectrum["peaks"], ms2_tolerance_in_da=0.02
        )
        np.testing.assert_almost_equal(similarity, [1.0, 0.22299, 0.66897, 0.66897], decimal=5)

    def test_neutral_loss_search(self):
        similarity = self.flash_entropy.search(
            precursor_mz=self.query_spectrum["precursor_mz"], peaks=self.query_spectrum["peaks"], method="neutral_loss", ms2_tolerance_in_da=0.02
        )
        np.testing.assert_almost_equal(similarity, [1.0, 0.0, 0.44598, 0.22299], decimal=5)
        similarity, matched_peaks = self.flash_entropy.search(
            precursor_mz=self.query_spectrum["precursor_mz"],
            peaks=self.query_spectrum["peaks"],
            method="neutral_loss",
            ms2_tolerance_in_da=0.02,
            output_matched_peak_number=True,
        )
        np.testing.assert_almost_equal(similarity, [1.0, 0.0, 0.44598, 0.22299], decimal=5)
        np.testing.assert_almost_equal(matched_peaks, [4, 0, 2, 1], decimal=5)

    def test_open_search(self):
        similarity = self.flash_entropy.search(peaks=self.query_spectrum["peaks"], method="open", ms2_tolerance_in_da=0.02)
        np.testing.assert_almost_equal(similarity, [1.0, 0.22299, 0.22299, 0.44598], decimal=5)
        similarity, matched_peaks = self.flash_entropy.search(
            peaks=self.query_spectrum["peaks"], method="open", ms2_tolerance_in_da=0.02, output_matched_peak_number=True
        )
        np.testing.assert_almost_equal(similarity, [1.0, 0.22299, 0.22299, 0.44598], decimal=5)
        np.testing.assert_almost_equal(matched_peaks, [4, 1, 1, 2], decimal=5)

    def test_identity_search(self):
        similarity = self.flash_entropy.search(method="open", peaks=self.query_spectrum["peaks"], ms2_tolerance_in_da=0.02)
        library_precursor_mz = np.array([x["precursor_mz"] for x in self.spectral_library], dtype=np.float32)
        similarity[np.abs(library_precursor_mz - self.query_spectrum["precursor_mz"]) > 0.01] = 0
        np.testing.assert_almost_equal(similarity, [1.0, 0.0, 0.0, 0.0], decimal=5)
        similarity, matched_peaks = self.flash_entropy.search(
            method="open",
            peaks=self.query_spectrum["peaks"],
            ms2_tolerance_in_da=0.02,
            output_matched_peak_number=True,
        )
        similarity[np.abs(library_precursor_mz - self.query_spectrum["precursor_mz"]) > 0.01] = 0
        matched_peaks[np.abs(library_precursor_mz - self.query_spectrum["precursor_mz"]) > 0.01] = 0
        np.testing.assert_almost_equal(similarity, [1.0, 0.0, 0.0, 0.0], decimal=5)
        np.testing.assert_almost_equal(matched_peaks, [4, 0, 0, 0], decimal=5)


class TestDynamicEntropySearchMetadata(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.search = DynamicEntropySearch(path_data=directory.name)
        # Release memory maps before removing their files, including on Windows.
        self.addCleanup(setattr, self, "search", None)
        self.spectra = [
            {"id": "first", "precursor_mz": 150.0, "peaks": np.array([[100.0, 1.0]], dtype=np.float32)},
            {"id": "second spectrum", "precursor_mz": 220.0, "peaks": np.array([[200.0, 1.0]], dtype=np.float32)},
            {"id": "third", "precursor_mz": 250.0, "peaks": np.array([[201.0, 1.0]], dtype=np.float32)},
        ]
        # Metadata is available as soon as spectra are added, before building the search index.
        self.search.add_new_spectra(self.spectra[:2], clean=False)
        self.search.add_new_spectra(self.spectra[2:], clean=False)

    def assertSpectrumEqual(self, actual, expected):
        self.assertIsInstance(actual, dict)
        self.assertEqual(actual.keys(), expected.keys())
        self.assertEqual(actual["id"], expected["id"])
        self.assertEqual(actual["precursor_mz"], expected["precursor_mz"])
        np.testing.assert_array_equal(actual["peaks"], expected["peaks"])

    def test_getitem_scalar_returns_metadata(self):
        for index in (0, 2, np.int32(1), np.int64(2), np.uint32(0), np.uint64(1)):
            with self.subTest(index=index, index_type=type(index)):
                self.assertSpectrumEqual(self.search[index], self.spectra[int(index)])

    def test_getitem_batch_preserves_order_and_duplicates(self):
        for indices in (
            [2, 0, 2],
            (2, 0, 2),
            iter([2, 0, 2]),
            (index for index in [2, 0, 2]),
            np.array([2, 0, 2], dtype=np.int64),
            np.array([2, 0, 2], dtype=np.uint64),
        ):
            with self.subTest(indices=indices):
                result = self.search[indices]
                self.assertIsInstance(result, list)
                self.assertEqual(len(result), 3)
                for actual, expected in zip(result, [self.spectra[2], self.spectra[0], self.spectra[2]]):
                    self.assertSpectrumEqual(actual, expected)

    def test_getitem_single_element_batch_returns_list(self):
        result = self.search[[1]]
        self.assertIsInstance(result, list)
        self.assertEqual(len(result), 1)
        self.assertSpectrumEqual(result[0], self.spectra[1])

    def test_getitem_range(self):
        result = self.search[range(3)]
        self.assertEqual(len(result), 3)
        for actual, expected in zip(result, self.spectra):
            self.assertSpectrumEqual(actual, expected)

    def test_getitem_empty_batch(self):
        for indices in ([], (), iter(()), np.array([], dtype=np.int64)):
            with self.subTest(indices=indices):
                self.assertEqual(self.search[indices], [])

    def test_getitem_rejects_out_of_range_indices(self):
        for index in (3, 4, np.int64(3), np.uint64(4)):
            with self.subTest(index=index):
                with self.assertRaises(IndexError):
                    self.search[index]
            with self.subTest(indices=[0, index]):
                with self.assertRaises(IndexError):
                    self.search[[0, index]]

    def test_getitem_after_reopening_library(self):
        self.search.build_index()
        self.search.write()
        search = DynamicEntropySearch(path_data=self.search.path_data)
        self.assertSpectrumEqual(search[np.uint64(1)], self.spectra[1])
        result = search[np.array([2, 0], dtype=np.uint64)]
        self.assertEqual(len(result), 2)
        self.assertSpectrumEqual(result[0], self.spectra[2])
        self.assertSpectrumEqual(result[1], self.spectra[0])

    def test_topn_search_retrieves_metadata_using_numpy_indices(self):
        self.search.build_index()
        self.search.write()
        result = self.search.search_topn_matches(method="open", peaks=self.spectra[1]["peaks"], topn=1, clean=False)
        self.assertEqual(len(result), 1)
        self.assertAlmostEqual(result[0].pop("open_search_entropy_similarity"), 1.0)
        self.assertSpectrumEqual(result[0], self.spectra[1])


if __name__ == "__main__":
    unittest.main()
