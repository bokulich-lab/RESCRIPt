# ----------------------------------------------------------------------------
# Copyright (c) 2019-2026, QIIME 2 development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE, distributed with this software.
# ----------------------------------------------------------------------------

import os
import tempfile
import hashlib
import shutil
import gzip
import warnings

import qiime2
from urllib.request import urlretrieve
from urllib.error import HTTPError
from q2_types.feature_data import RNAFASTAFormat, AlignedRNAFASTAFormat
from qiime2.plugin import CaptureHolder, IContext
from qiime2.core.exceptions import RachisWarning


def get_silva_data(ctx: IContext,
                   version: str = '144',
                   target: str = 'SSURef_NR99',
                   include_organism_name_labels: bool = False,
                   rank_propagation: bool = True,
                   ranks: list = None,
                   seq_format: CaptureHolder[str] = None,
                #    download_sequences: bool = None,
                   ) -> tuple[qiime2.Artifact,
                              qiime2.Artifact,
                              qiime2.Artifact]:
    # # TODO(2027.1): Remove `download_sequences` compatibility handling.
    # if download_sequences is not None:
    #     warnings.warn(
    #         "The `download_sequences` parameter is deprecated and will be "
    #         "removed in a future version. Use `seq_format` instead.",
    #         RachisWarning,
    #         stacklevel=2,
    #     )

    # seq_format = CaptureHolder.get_or_set(
    #     seq_format,
    #     lambda: 'none' if download_sequences is False else 'unaligned'
    # )

    # if download_sequences is False and seq_format != 'none':
    #     raise ValueError(
    #         "`download_sequences=False` requires `seq_format='none'`."
    #     )
    # if download_sequences is True and seq_format == 'none':
    #     raise ValueError(
    #         "`download_sequences=True` conflicts with `seq_format='none'`."
    #     )

    # download data from SILVA
    print('Downloading raw files may take some time... get some coffee.')

    queries = _assemble_silva_data_urls(version, target, seq_format)
    results = _retrieve_data_from_silva(queries)
    # parse taxonomy
    parse_taxonomy = ctx.get_action('rescript', 'parse_silva_taxonomy')
    taxonomy, = parse_taxonomy(
        taxonomy_tree=results['taxonomy tree'],
        taxonomy_map=results['taxonomy map'],
        taxonomy_ranks=results['taxonomy ranks'],
        include_organism_name_labels=include_organism_name_labels,
        ranks=ranks,
        rank_propagation=rank_propagation)
    # if skipping sequences, need to output an empty sequence file.
    if seq_format == 'unaligned' or seq_format == 'none':
        results['aligned sequences'] = qiime2.Artifact.import_data(
            'FeatureData[AlignedRNASequence]', AlignedRNAFASTAFormat())
    if seq_format == 'aligned' or seq_format == 'none':
        results['sequences'] = qiime2.Artifact.import_data(
            'FeatureData[RNASequence]', RNAFASTAFormat())
    return results['sequences'], results['aligned sequences'], taxonomy


def _assemble_silva_data_urls(version, target, seq_format):
    '''Generate SILVA urls, given database version and reference target.'''
    # assemble target urls
    ref_map = {'SSURef_NR99': 'ssu_ref_nr',
               'SSURef_Nr99': 'ssu_ref_nr',
               'SSURef': 'ssu_ref',
               'LSURef_NR99': 'lsu_ref_nr',
               'LSURef': 'lsu_ref'}
    # handle silly inconsistencies in filenames between versions
    if target == 'SSURef_NR99' and float(version) < 138:
        target = 'SSURef_Nr99'
    insert = ref_map[target]

    # Now compile URLs
    base_url = 'https://www.arb-silva.de/fileadmin/silva_databases/'\
               'release_{0}/Exports/'.format(version.replace('.', '_'))
    # ^^ Note the '.format()' above. This handles folder / file naming
    # inconsistency. e.g. folder name for version 138.1 contains the string
    # "138_1", while the filenames within that directory contain the string
    # "138.1". We'll need to modify the variable `version` and replace '.'
    # with '_' for the folder name. May need to update this in the future,
    # if we find more inconsistencies.

    # construct file urls
    base_url_seqs = base_url + 'SILVA_{0}_{1}_tax_silva_trunc.fasta.gz'.format(
        version, target)
    base_url_seqs_aln = base_url + \
        'SILVA_{0}_{1}_tax_silva_full_align_trunc.fasta.gz'.format(
            version, target)
    base_url_taxmap = '{0}taxonomy/taxmap_slv_{1}_{2}'.format(
        base_url, insert, version)

    # SILVA 144 taxmap file schema has changed to
    # `taxmap_slv_ssu_ref144.txt.gz`
    # Prior versions of silva have always been in the form of:
    #  `taxmap_slv_ssu_ref_144.txt.gz`
    if target == 'SSURef' and float(version) >= 144:
        under = ''
    else:
        under = '_'

    base_url_taxmap = '{0}taxonomy/taxmap_slv_{1}{2}{3}'.format(
        base_url, insert, under, version)

    # More SILVA release inconsistencies
    if target == 'SSURef' and version == '132':
        base_url_taxmap += '-corrected.txt.gz'
    else:
        base_url_taxmap += '.txt.gz'
    base_url_tax = '{0}taxonomy/tax_slv_{1}_{2}'.format(
        base_url, insert.split('_')[0], version)

    # tree & taxonomy urls
    tree_url = base_url_tax + '.tre'
    tax_url = base_url_tax + '.txt'
    # add ".gz" for the following versions:
    if version in ['138', '138.1', '138.2', '144']:
        tree_url += '.gz'
        tax_url += '.gz'

    # download and validate silva files
    queries = [('aligned sequences', base_url_seqs_aln,
                'FeatureData[AlignedRNASequence]'),
               ('sequences', base_url_seqs, 'FeatureData[RNASequence]'),
               ('taxonomy map', base_url_taxmap, 'FeatureData[SILVATaxidMap]'),
               ('taxonomy tree', tree_url, 'Phylogeny[Rooted]'),
               ('taxonomy ranks', tax_url, 'FeatureData[SILVATaxonomy]')]

    # optionally skip downloading sequences
    if seq_format == 'none': # or 'download_sequences' == 'False':
        queries = queries[2:]
    if seq_format == 'unaligned':
        queries = queries[1:]
    if seq_format == 'aligned':
        queries = [queries[0]] + queries[2:]

    return queries


def _retrieve_data_from_silva(queries):
    '''
    Download data from SILVA, given a list of queries.

    queries: list of tuples of (str, str, str)
        (name, urlpath, QIIME 2 artifact type)
    '''
    results = dict()
    with tempfile.TemporaryDirectory() as tmpdirname:
        for name, query, dtype in queries:
            print('retrieving {0} from: {1}'.format(name, query))
            # grab url
            destination = os.path.join(tmpdirname, os.path.basename(query))
            urlretrieve(query, destination)
            file_md5 = _get_md5(destination)
            # grab expected md5
            # NOTE: SILVA is missing md5s for some files, so we will just skip
            try:
                md5_destination = os.path.join(tmpdirname, 'md5')
                urlretrieve(query + '.md5', md5_destination)
                exp_md5 = _read_silva_md5(md5_destination)
                # validate md5 checksum
                _validate_md5(exp_md5, file_md5, query)
            # if we get an HTTPError just move on, the md5 file does not exist
            except HTTPError:
                msg = ("No md5 file was detected in the SILVA archive for the "
                       "following file. No action is required, but be aware "
                       "that md5-hash validation was not performed for this "
                       "file: " + query)
                warnings.warn(msg, UserWarning)
            # gunzip on demand (SILVA releases are inconsistently gzipped)
            try:
                unzipped_destination = os.path.splitext(destination)[0]
                _gzip_decompress(destination, unzipped_destination)
                destination = unzipped_destination
            except OSError:
                pass
            # import as artifacts
            results[name] = qiime2.Artifact.import_data(
                dtype, destination, validate_level="min"
            )
    return results


def _validate_md5(exp_md5, file_md5, filename):
    if not exp_md5 == file_md5:
        raise ValueError('md5 sums do not match. Manually verify md5 sums '
                         'before proceeding.\nTarget file: {0}\nExpected md5: '
                         '{1}\nObserved md5: {2}\n'.format(
                             filename, exp_md5, file_md5))


# This function is specific for reading the SILVA md5 record files, which are
# a single line txt file in the format "md5  filename"
def _read_silva_md5(file):
    with open(file, 'r') as _md5:
        _md5 = _md5.read().split(' ')[0]
    return _md5


def _get_md5(file, chunksize=8192):
    md5_hash = hashlib.md5()
    with open(file, "rb") as f:
        for chunk in iter(lambda: f.read(chunksize), b""):
            md5_hash.update(chunk)
    return md5_hash.hexdigest()


def _gzip_decompress(input_fp, output_fp):
    with gzip.open(input_fp, 'rt') as temp_in:
        with open(output_fp, 'w') as temp_out:
            shutil.copyfileobj(temp_in, temp_out)
