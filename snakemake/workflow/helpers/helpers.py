import csv

from collections import defaultdict
from functools import cache

from helpers import __version__

def get_version() -> str:
    return __version__

@cache
def parse_samplesheet(samplesheet: str) -> dict[dict[str]]:
    """
    Parses a given tab-separated samplesheet into a dictionary.
    {"PD1111a": {"1": "/path/to/file.bam", "2": "/path/to/file.bam"},
    ...
    }
    """
    sample_list = defaultdict(lambda: defaultdict(str))

    with open(samplesheet) as samples:
        for sample in csv.DictReader(samples, delimiter="\t"):
            sample_list[sample["sample_id"]][sample["lane"]] = sample["path"]

    return sample_list

@cache
def get_sample_normals(sample_normals: str) -> dict[list[str]]:
    """
    Parses a given tab-separated list of sample-normal pairs into a dictionary.
    The value is a list of the normal ID and whether to compute a neat CRAM.
    {"PD1111a": ["PD1111b", 0],
    "PD1111c": ["PD1111c", 1],
    ...
    }
    """
    sn_pairs = defaultdict(lambda: list(str))

    # TODO: validate config to avoid obtuse crash messages
    with open(sample_normals) as sn:
        for pair in csv.DictReader(sn, delimiter="\t"):
            sn_pairs[pair["sample_id"]] = [pair["normal_id"], int(pair["neat"])]

    return sn_pairs

@cache
def get_samples(sample_normals: str) -> list[str]:
    """
    Returns a list of tumour samples in the experiment.
    """
    samples = get_sample_normals(sample_normals).keys()

    return list(samples)

@cache
def get_neat_samples(sample_normals: str) -> list[str]:
    """
    Returns a list of samples in the experiment for which the neat CRAM is to be
    computed.
    """
    sn = get_sample_normals(sample_normals)
    return [sample for sample, [normal, neat] in sn.items() if neat == 1]
