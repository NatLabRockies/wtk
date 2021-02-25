# -*- coding: utf-8 -*-
"""
Module to convert WTK .nc files to timeseries .h5 files
"""
from collections import OrderedDict
import h5py
import logging
import numpy as np
import os
import pandas as pd
import shutil
import time

from rex.rechunk_h5.rechunk_h5 import to_records_array

logger = logging.getLogger(__name__)


class CombineDomains:
    """
    Class to handle combination of Mexico and Canada domains
    """
    def __init__(self, upper_h5, lower_h5, out_h5, meta_paths=(None, None),
                 sources=None, process_dir=None):
        """
        Parameters
        ----------
        upper_h5 : str
            Path to .h5 file for upper part of domain
        lower_h5 : str
            Path to .h5 file for lower part of domain
        out_h5 : str
            Path to output .h5 file
        meta_paths : tuple
            Path to (upper, lower) domain meta data .csv files
        sources : tuple
            Sources for each part of domain
        process_dir : str
            Temporary directory to process .h5 file into before moving to
            h5_path
        chunks : tuple
            Dataset chunk size
        """
        logger.info('Combining {} and {} into {}'
                    .format(upper_h5, lower_h5, out_h5))
        self._upper_h5 = upper_h5
        self._lower_h5 = lower_h5
        self._out_file = os.path.basename(out_h5)
        if process_dir is not None:
            self._final_path = out_h5
            self._h5_path = os.path.join(process_dir, os.path.basename(out_h5))
        else:
            self._final_path = None
            self._h5_path = out_h5

        self._out_h5 = h5py.File(self._h5_path, 'w')
        self._metas = self._combine_meta(meta_paths=meta_paths,
                                         sources=sources)
        self._time_index = self._combine_time_index()
        self._dsets = None

    def __enter__(self):
        return self

    def __exit__(self, type, value, traceback):
        self.close()

        if type is not None:
            raise

    @property
    def domains(self):
        """
        (upper, lower) domain .h5 paths

        Returns
        -------
        domains : (tuple)
        """
        domains = (self._upper_h5, self._lower_h5)
        return domains

    @property
    def meta(self):
        """
        meta records array

        Returns
        -------
        meta : np.rec.array
            site meta data array
        """
        meta = pd.concat(self._metas)
        meta = to_records_array(meta)

        return meta

    @property
    def time_index(self):
        """
        datetime index

        Returns
        -------
        time_index : pandas.DatetimeIndex
            Datetime Index for dataset arrays
        """
        return self._time_index

    @property
    def shape(self):
        """
        Dataset shape

        Returns
        -------
        shape : tuple
            shape of dataset arrays -> (timesteps, sites)
        """
        time_index = self.time_index
        meta = self.meta
        if time_index is not None and meta is not None:
            shape = (len(time_index), len(meta))
        else:
            shape = None

        return shape

    @property
    def dsets(self):
        """
        Datasets to combine, must be present in both domains

        Returns
        -------
        vars : list
            Variable datasets to combine
        """
        skip = ('meta', 'time_index', 'coordinates')
        vars = None
        for h5_file in self.domains:
            with h5py.File(h5_file, 'r') as f:
                var_list = [var for var in list(f)
                            if var not in skip]
                if vars is None:
                    vars = var_list
                else:
                    vars = np.intersect1d(vars, var_list)

        return vars

    def close(self):
        """
        Close h5 instance
        """
        self._out_h5.close()
        if self._final_path is not None:
            logger.debug('\t- Copying {} to {}'
                         .format(self._h5_path, self._final_path))
            shutil.copy(self._h5_path, self._final_path)
            os.remove(self._h5_path)
            self._h5_path, self._final_path = self._final_path, None

    def _combine_meta(self, meta_paths=(None, None), sources=None):
        """
        Combine and write meta to disc

        Parameters
        ----------
        meta_paths : tuple
            Path to (upper, lower) domain meta data .csv files
        sources : tuple
            Sources for each part of domain
        """
        if sources is not None and len(sources) != 2:
            msg = ("A unique source value must be supplied for the Upper and "
                   "Lower domains")
            logger.error(msg)
            raise ValueError(msg)

        metas = []
        for i, (domain, meta_path) in enumerate(zip(self.domains, meta_paths)):
            with h5py.File(domain, 'r') as f:
                domain_meta = pd.DataFrame(f['meta'][...])

            if meta_path is None:
                meta = domain_meta
            else:
                meta = pd.read_csv(meta_path)
                if 'mask' in meta:
                    meta = meta.loc[meta['mask']].reset_index(drop=True)
                    meta = meta.drop(columns='mask')

                if len(domain_meta) != len(meta):
                    f_name = os.path.basename(domain)
                    msg = 'Meta for {} is not the right size!'.format(f_name)
                    logger.error(msg)
                    raise RuntimeError(msg)

            if sources is not None:
                meta['source'] = sources[i]

            mask_col = [c for c in meta.columns if '_comb' in c]
            if mask_col:
                assert len(mask_col) == 1, 'Multiple mask columns present'
                mask = meta[mask_col[0]].values
                meta = meta.drop(columns=mask_col)
                meta = meta.loc[mask]

            metas.append(meta)

        return metas

    def _combine_time_index(self):
        """
        Compare time_index between domain .h5 file and write to combined .h5
        """
        time_index = []
        for domain_h5 in self.domains:
            with h5py.File(domain_h5, 'r') as f:
                tx = f['time_index'][...]

            time_index.append(tx)

        if np.array_equal(time_index[0], time_index[1]):
            time_index = time_index[0]
        else:
            msg = ("'time_index' does not match between {} and {}"
                   .format(self._upper_h5, self._lower_h5))
            logger.error(msg)
            raise RuntimeError(msg)

        return time_index

    @staticmethod
    def _get_domain_chunks(chunk_groups):
        """
        Extract domain slice and chunk slice for each chunk in domain

        Parameters
        ----------
        chunk_groups : pandas.DataFrame.groups
            Pandas DataFrame groups mapping chunk # to chunk pos and domain gid

        Returns
        -------
        chunks_map : OrderedDict
            Ordered Dictionary with {chunk_numb: (chunk_slice, domain_slice)}
        """
        chunks_map = OrderedDict()
        for chunk, chunk_df in chunk_groups:
            chunk_slice = slice(chunk_df['chunk_id'].min(),
                                chunk_df['chunk_id'].max() + 1, None)
            d_s = chunk_df['gid'].min()
            d_e = chunk_df['gid'].max() + 1
            if len(chunk_df) < (d_e - d_s):
                domain_slice = chunk_df['gid'].values

            else:
                domain_slice = slice(d_s, d_e, None)

            chunks_map[chunk] = chunk_slice, domain_slice

        return chunks_map

    def _get_chunk_slices(self, chunk_size):
        """
        Determine domain to combined chunk mapping

        Parameters
        ----------
        chunk_size : int
            Size of data to extract in each iteration

        Returns
        -------
        chunks_u : OrderedDict
            Ordered Dictionary with {chunk_numb: (chunk_slice, domain_slice)}
        chunks_l : OrderedDict
            Ordered Dictionary with {chunk_numb: (chunk_slice, domain_slice)}
        """
        # pylint: disable=unbalanced-tuple-unpacking
        meta_u, meta_l = self._metas

        u_sites = len(meta_u)
        l_sites = len(meta_l)
        sites = u_sites + l_sites
        chunks = np.ceil(sites / chunk_size).astype(int)
        chunk_list = np.repeat(np.arange(chunks), chunk_size)[:sites]
        chunk_pos = np.arange(sites)

        # Upper domain chunks
        chunks_u = pd.DataFrame({'gid': meta_u.index,
                                 'chunk_id': chunk_pos[:u_sites],
                                 'chunk': chunk_list[:u_sites]})
        chunks_u = self._get_domain_chunks(chunks_u.groupby('chunk'))

        # Lower domain chunks
        l_sites = len(meta_l)
        chunks_l = pd.DataFrame({'gid': meta_l.index,
                                 'chunk_id': chunk_pos[-l_sites:],
                                 'chunk': chunk_list[-l_sites:]})
        chunks_l = self._get_domain_chunks(chunks_l.groupby('chunk'))

        return chunks_u, chunks_l

    def _check_dset(self, dset_name):
        """
        Check to ensure dataset is in both domains and extract
        dataset attributes

        Parameters
        ----------
        dset_name : str
            Dataset to check
        """
        attrs = None
        dtype = None
        chunks = None
        for domain_h5 in self.domains:
            with h5py.File(domain_h5, 'r') as f:
                if dset_name in f:
                    ds = f[dset_name]
                    dset_attrs = dict(ds.attrs.items())
                    dset_chunks = ds.chunks
                    dset_dtype = ds.dtype
                else:
                    msg = '{} not in {}'.format(dset_name, domain_h5)
                    logger.error(msg)
                    raise ValueError(msg)

            if attrs is None:
                attrs = dset_attrs
            else:
                if dset_attrs != attrs:
                    msg = ("{} attributes do not match between domains"
                           .format(dset_name))
                    logger.error(msg)
                    raise RuntimeError(msg)

            if chunks is None:
                chunks = dset_chunks
            else:
                if dset_chunks != chunks:
                    msg = ("{} chunks do not match between domains"
                           .format(dset_name))
                    logger.error(msg)
                    raise RuntimeError(msg)

            if dtype is None:
                dtype = dset_dtype
            else:
                if dset_dtype != dtype:
                    msg = ("{} dtypes do not match between domains"
                           .format(dset_name))
                    logger.error(msg)
                    raise RuntimeError(msg)

        return attrs, chunks, dtype

    @staticmethod
    def _extract_dset_chunk(ds, domain_slice):
        """
        Extract chunk from domain dataset

        Parameters
        ----------
        ds : h5py.File.dataset
            Open dataset instance
        domain_slice : slice | list

        Returns
        -------
        dset_chunk : ndarray
            Chunk of dataset from domain .h5 file
        """
        if isinstance(domain_slice, slice):
            dset_chunk = ds[:, domain_slice]
        else:
            sections = np.split(domain_slice,
                                np.where(np.diff(domain_slice) != 1)[0] + 1)
            shape = (ds.shape[0], len(domain_slice))
            dset_chunk = np.empty(shape, dtype=ds.dtype)
            s = 0
            for s_pos in sections:
                e = s + len(s_pos)
                s_slice = slice(s_pos.min(), s_pos.max() + 1)
                msg = ('Section slice does not match chunk slice:'
                       '\n\t- Section length = {}'
                       '\n\t- Slice length = {}'
                       '\n\t- Section (min, max) = ({}, {})'
                       .format(len(s_pos), (s_slice.stop - s_slice.start),
                               s_pos.min(), s_pos.max()))
                if (e - s) != (s_slice.stop - s_slice.start):
                    logger.error(msg)
                    raise RuntimeError(msg)
                try:
                    data = ds[:, s_slice]
                    dset_chunk[:, s:e] = data
                except Exception as ex:
                    msg += ('\n\t- ds.shape = {}'
                            '\n\t- dset_chunk.shape = {}'
                            '\n\t- ds[:, {}].shape = {}'
                            '\n\t- {}'
                            .format(ds.shape, dset_chunk.shape, s_slice,
                                    data.shape, ex))
                    logger.exception(msg)
                    raise

                s = e

        return dset_chunk

    def _transfer_domain_dset(self, domain_h5, dset_name, slice_map):
        """
        Transfer dataset from domain to combined .h5

        Parameters
        ----------
        domain_h5 : str
            Path to domain .h5 file
        dset_name : str
            Dataset to transfer
        slice_map : dict
            Dictionary mapping slices from the domain .h5 to the combined .h5
        """
        ds_out = self._out_h5[dset_name]
        with h5py.File(domain_h5, 'r') as f:
            ds_domain = f[dset_name]
            for chunk, (chunk_slice, domain_slice) in slice_map.items():
                data = self._extract_dset_chunk(ds_domain, domain_slice)
                ds_out[:, chunk_slice] = data

                logger.debug('\t- Chunk {} transfered'.format(chunk))

    def _combine_dset(self, dset_name, chunks_to_process=None):
        """
        Combine given dataset

        Parameters
        ----------
        dset_name : str
            Dataset to combine
        chunks_to_process : int
            Number of chunks to process at a time
        """
        ts = time.time()
        logger.info('- combining {}'.format(dset_name))
        dset_attrs, dset_chunks, dset_dtype = \
            self._check_dset(dset_name)
        dset_shape = self.shape
        if dset_shape is None:
            msg = "'time_index' and 'meta' have not been combined!"
            logger.error(msg)
            raise RuntimeError(msg)

        ds = self._out_h5.create_dataset(dset_name, shape=dset_shape,
                                         dtype=dset_dtype, chunks=dset_chunks)
        if dset_attrs:
            for attr, value in dset_attrs.items():
                ds.attrs[attr] = value

        process_chunk_size = dset_chunks[1]
        if chunks_to_process is not None:
            process_chunk_size *= chunks_to_process

        domain_slices = self._get_chunk_slices(process_chunk_size)
        for domain_h5, slice_map in zip(self.domains, domain_slices):
            logger.info('\t- Transfering data from {}'.format(domain_h5))
            self._transfer_domain_dset(domain_h5, dset_name, slice_map)

        tt = (time.time() - ts) / 60
        logger.info('\t - combined in {:.4f} minutes'.format(tt))

    def _combine(self, chunks_to_process=None):
        """
        Combine WTK .h5 files

        Parameters
        ----------
        chunks_to_process : int
            Number of chunks to process at a time
        """
        self._out_h5.create_dataset('meta', shape=self.meta.shape,
                                    dtype=self.meta.dtype, data=self.meta)
        logger.info('- meta combined')

        self._out_h5.create_dataset('time_index',
                                    shape=self.time_index.shape,
                                    dtype=self.time_index.dtype,
                                    data=self.time_index)
        logger.info('- time_index combined')

        for dset_name in self.dsets:
            self._combine_dset(dset_name, chunks_to_process=chunks_to_process)

        if self._final_path is not None:
            logger.debug('\t- Copying {} to {}'
                         .format(self._h5_path, self._final_path))
            shutil.copy2(self._h5_path, self._final_path)
            os.remove(self._h5_path)
            self._h5_path, self._final_path = self._final_path, None

    @classmethod
    def combine(cls, upper_h5, lower_h5, out_h5, meta_paths=(None, None),
                sources=None, process_dir=None, chunks_to_process=None):
        """
        Combine upper and lower .h5 files into combine output .h5 file

        Parameters
        ----------
        upper_h5 : str
            Path to .h5 file for upper part of domain
        lower_h5 : str
            Path to .h5 file for lower part of domain
        out_h5 : str
            Path to output .h5 file
        meta_paths : tuple
            Meta files for upper and lower domain
        sources : tuple
            Sources for each part of domain
        process_dir : str
            Temporary directory to process .h5 file into before moving to
            h5_path
        chunks_to_process : int
            Number of chunks to process at a time
        """
        with cls(upper_h5, lower_h5, out_h5, process_dir=process_dir,
                 meta_paths=meta_paths, sources=sources) as combine:
            combine._combine(chunks_to_process=chunks_to_process)

    @classmethod
    def combine_canada(cls, canada_h5, conus_h5, out_h5, canada_meta=None,
                       conus_meta=None, process_dir=None,
                       chunks_to_process=None):
        """
        Combine Canada and 3Tier WTK data

        Parameters
        ----------
        canada_h5 : str
            Path to .h5 file for canada domain (upper)
        conus_h5 : str
            Path to .h5 file for 3Teir domain (lower)
        out_h5 : str
            Path to output .h5 file
        canada_meta : str
            Path to Mexico meta data
        conus_meta : str
            Path to 3Teir (CONUS) meta data
        process_dir : str
            Temporary directory to process .h5 file into before moving to
            h5_path
        chunks : tuple
            Dataset chunk size
        chunks_to_process : int
            Number of chunks to process at a time
        """
        sources = ('WTK_Canada (NARIS)', 'WTK (3Tier)')
        cls.combine(canada_h5, conus_h5, out_h5, process_dir=process_dir,
                    meta_paths=(canada_meta, conus_meta), sources=sources,
                    chunks_to_process=chunks_to_process)

    @classmethod
    def combine_mexico(cls, mexico_h5, conus_h5, out_h5, mexico_meta=None,
                       conus_meta=None, process_dir=None,
                       chunks_to_process=None):
        """
        Combine Mexico and 3Teir WTK data

        Parameters
        ----------
        mexico_h5 : str
            Path to .h5 file for Mexico domain (lower)
        conus_h5 : str
            Path to .h5 file for 3Teir domain (upper)
        out_h5 : str
            Path to output .h5 file
        mexico_meta : str
            Path to Mexico meta data
        conus_meta : str
            Path to 3Teir (CONUS) meta data
        process_dir : str
            Temporary directory to process .h5 file into before moving to
            h5_path
        chunks : tuple
            Dataset chunk size
        chunks_to_process : int
            Number of chunks to process at a time
        """
        sources = ('WTK (3Tier)', 'WTK_Mexico (NARIS)')
        cls.combine(conus_h5, mexico_h5, out_h5, process_dir=process_dir,
                    meta_paths=(conus_meta, mexico_meta), sources=sources,
                    chunks_to_process=chunks_to_process)
