import numpy as np
import pytest

from ms_entropy import (
    DynamicEntropySearchCore,
    FlashEntropySearchCore,
    FlashEntropySearchCoreForDynamicIndexing,
    FlashEntropySearchCoreLowMemory,
    FlashEntropySearchCoreMediumMemory,
    clean_spectrum,
)


def _spectra():
    return [
        {"precursor_mz": 150.0, "peaks": clean_spectrum(np.array([[41.0, 1.0], [69.0, 0.5]], dtype=np.float32))},
        {"precursor_mz": 250.0, "peaks": clean_spectrum(np.array([[55.0, 0.3], [91.0, 1.0]], dtype=np.float32))},
    ]


def _write_built_index(core_class, path):
    core = core_class(path_data=path)
    core.build_index(_spectra())
    core.write()


def _write_dynamic_indexing_index(core_class, path):
    core = core_class(path_data=path)
    core.index = [tuple(np.zeros(1, dtype=dtype) for dtype in (np.int64, np.float32, np.float32, np.uint32)), None]
    core.write()


CORES = [
    (FlashEntropySearchCore, _write_built_index, "all_ions_mz.npy", "information.json"),
    (FlashEntropySearchCoreLowMemory, _write_built_index, "all_ions_mz.npy", "information.json"),
    (FlashEntropySearchCoreMediumMemory, _write_built_index, "all_ions_mz.npy", "information.json"),
    (FlashEntropySearchCoreForDynamicIndexing, _write_dynamic_indexing_index, "all_ions_mz.bin", "information.json"),
    (DynamicEntropySearchCore, _write_built_index, "block_ions_info.bin", "information_dynamic.json"),
]


@pytest.mark.parametrize("core_class, write_index, array_file, information_file", CORES)
def test_read_returns_false_without_an_index(tmp_path, core_class, write_index, array_file, information_file):
    assert core_class(path_data=tmp_path).read() is False


@pytest.mark.parametrize("core_class, write_index, array_file, information_file", CORES)
def test_read_raises_for_an_incomplete_index(tmp_path, core_class, write_index, array_file, information_file):
    for missing in (array_file, information_file):
        path = tmp_path / missing.replace(".", "_")
        write_index(core_class, path)
        assert core_class(path_data=path).read() is True

        (path / missing).unlink()
        with pytest.raises(FileNotFoundError, match=missing):
            core_class(path_data=path).read()


def test_dynamic_indexing_read_raises_when_only_the_neutral_loss_mz_file_is_left(tmp_path):
    (tmp_path / "ions_mz_for_nl.bin").touch()
    with pytest.raises(FileNotFoundError, match="information.json"):
        FlashEntropySearchCoreForDynamicIndexing(path_data=tmp_path).read()
