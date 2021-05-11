# -*- coding: utf-8 -*-
"""
Module to assess final .h5 quality by computing min, mean, max values for
all datasets
"""
from concurrent.futures import as_completed
import logging
import numpy as np
import os
import pandas as pd

from rex import WindResource, MultiFileWTK
from rex.utilities.execution import SpawnProcessPool
from rex.utilities.utilities import check_res_file, slice_sites

logger = logging.getLogger(__name__)


class QAQC:
    """
    Assess WTK .h5 quality by computing min, mean, max values
    """
    def __init__(self, wtk_h5, datasets=None):
        """
        Parameters
        ----------
        wtk_h5 : str
            Path to WTK .h5 file to QA/QC
        datasets : str | list | None
            Datasets to QA/QC, will be checked to ensure they are in wtk_h5,
            if datasets = None, all resource datasets will be QA/QC'd
        """
        mutli_file, _ = check_res_file(wtk_h5)
        self._wtk_h5 = wtk_h5
        if mutli_file:
            self._res_cls = MultiFileWTK
        else:
            self._res_cls = WindResource

        self._datasets = self._check_datasets(wtk_h5, datasets)

    @property
    def wtk_h5(self):
        """
        WTK .h5 path. Can be a path to a single hourly .h5 file or a 5-min .h5
        directory or "path" (i.e., /dir/prefix*suffix.h5')

        Returns
        -------
        str
        """
        return self._wtk_h5

    @property
    def res_cls(self):
        """
        Resource handler class to use to access datasets, either:
        - WindResource (for hourly data)
        - MultiFileWTK (for 5-min data)

        Returns
        -------
        rex.WindResource | rex.MultiFileWTK
        """
        return self._res_cls

    @property
    def datasets(self):
        """
        Datasets to QA/QC

        Returns
        -------
        list
        """
        return self._datasets

    @staticmethod
    def _compute_stats(wtk_h5, dataset, sites_slice=None,
                       res_cls=WindResource):
        """
        Compute statistics (min, sum, max) for given dataset and sites

        Parameters
        ----------
        wtk_h5 : str
            Path to WTK .h5 file to QA/QC
        dataset : str
            Dataset to compute stats for
        sites_slice : slice, optional
            axis-1 (sites) slice to compute stats for, by default None
        res_cls : rex.WindResource | rex.MultiFileWTK
            Resource handler class to use to access datasets, either:
            - WindResource (for hourly data)
            - MultiFileWTK (for 5-min data)

        Returns
        -------
        res_stats : dict
            Dictionary of min, sum, max values computed for given dataset and
            sites subslice
        """
        if sites_slice is None:
            sites_slice = slice(None, None, None)

        with res_cls(wtk_h5) as f:
            res_data = f[dataset, :, sites_slice]

        res_stats = {'min': np.min(res_data),
                     'sum': np.sum(res_data),
                     'max': np.max(res_data)}

        return res_stats

    @staticmethod
    def _get_slices(wtk_h5, dataset, sites=None, chunks_per_slice=5,
                    res_cls=WindResource):
        """
        Get slices to extract

        Parameters
        ----------
        wtk_h5 : str
            Path to WTK .h5 file to QA/QC
        dataset : str
            Dataset to extract data from
        sites : list | slice, optional
            Subset of sites to extract, by default None or all sites
        chunks_per_slice : int, optional
            Number of chunks to extract in each slice, by default 5
        res_cls : rex.WindResource | rex.MultiFileWTK
            Resource handler class to use to access datasets, either:
            - WindResource (for hourly data)
            - MultiFileWTK (for 5-min data)

        Returns
        -------
        slices : list
            List of slices to extract
        shape : tuple
            Dataset shape
        """
        with res_cls(wtk_h5) as f:
            shape, _, chunks = f.get_dset_properties(dataset)

        if len(shape) != 2:
            msg = ('Cannot extract temporal stats for dataset {}, as it is '
                   'not a timeseries dataset!'.format(dataset))
            logger.error(msg)
            raise RuntimeError(msg)

        slices = slice_sites(shape, chunks, sites=sites,
                             chunks_per_slice=chunks_per_slice)

        return slices, shape

    @classmethod
    def qa_dataset(cls, wtk_h5, dataset, sites=None, max_workers=None,
                   chunks_per_worker=5, res_cls=WindResource):
        """
        QA/QC given dataset by computing min, mean, and max using given
        sites. If sites is None compute min/mean/max using all sites. Compute
        in parallel with given number of workers or in serial if max_workers=1

        Parameters
        ----------
        wtk_h5 : str
            Path to WTK .h5 file to QA/QC
        dataset : str
            Dataset to QA/QC
        sites : list | slice, optional
            Subset of sites to extract, by default None or all sites
        max_workers : None | int, optional
            Number of workers to use, if 1 run in serial, if None use all
            available cores, by default None
        chunks_per_worker : int, optional
            Number of chunks to extract on each worker, by default 5
        res_cls : rex.WindResource | rex.MultiFileWTK
            Resource handler class to use to access datasets, either:
            - WindResource (for hourly data)
            - MultiFileWTK (for 5-min data)

        Returns
        -------
        pandas.Series
            Pandas series with min/mean/max values for desired dataset
        """
        if max_workers is None:
            max_workers = os.cpu_count()

        slices, shape = cls._get_slices(wtk_h5, dataset, sites,
                                        chunks_per_slice=chunks_per_worker,
                                        res_cls=res_cls)
        n = np.multiply(*shape)
        if len(slices) == 1:
            max_workers = 1

        dset_stats = {'min': np.inf, 'sum': 0, 'max': 0}
        if max_workers > 1:
            msg = ('Running QA/QC for {} in parallel using {} workers'
                   .format(dataset, max_workers))
            logger.info(msg)

            loggers = [__name__, 'wtk', 'rex']
            with SpawnProcessPool(max_workers=max_workers,
                                  loggers=loggers) as exe:
                futures = []
                for sites_slice in slices:
                    future = exe.submit(cls._compute_stats,
                                        wtk_h5, dataset,
                                        sites_slice=sites_slice,
                                        res_cls=res_cls)
                    futures.append(future)

                for i, future in enumerate(as_completed(futures)):
                    res_stats = future.result()
                    dset_stats['min'] = np.min([dset_stats['min'],
                                                res_stats['min']])
                    dset_stats['sum'] += res_stats['sum']
                    dset_stats['max'] = np.max([dset_stats['max'],
                                                res_stats['max']])
                    logger.debug('Completed {} out of {} workers'
                                 .format((i + 1), len(futures)))
        else:
            msg = 'Running QA/QC for {} in serial'.format(dataset)
            logger.info(msg)
            res_stats = []
            for i, sites_slice in enumerate(slices):
                res_stats = cls._compute_stats(wtk_h5, dataset,
                                               sites_slice=sites_slice,
                                               res_cls=res_cls)
                dset_stats['min'] = np.min([dset_stats['min'],
                                            res_stats['min']])
                dset_stats['sum'] += res_stats['sum']
                dset_stats['max'] = np.max([dset_stats['max'],
                                            res_stats['max']])
                logger.debug('Completed {} out of {} sets of sites'
                             .format((i + 1), len(slices)))

        dset_sum = dset_stats.pop('sum')
        dset_stats['mean'] = dset_sum / n

        return pd.Series(dset_stats, name=dataset)

    def _check_datasets(self, datasets):
        """
        Ensure datasets to QA/QC are in wtk_h5

        Parameters
        ----------
        datasets : str | list | None
            Datasets to QA/QC, will be checked to ensure they are in wtk_h5,
            if datasets = None, all resource datasets will be QA/QC'd

        Returns
        -------
        datasets : list
            List of datasets to QA/QC
        """
        if datasets is not None and not isinstance(datasets, (list, tuple)):
            datasets = [datasets]

        with self.res_cls(self.wtk_h5) as f:
            if datasets is None:
                datasets = f.resource_datasets
            else:
                for dset in datasets:
                    if dset not in f:
                        msg = ("{} is not in {} and cannot be QA/QC'd!"
                               .format(dset, self.wtk_h5))
                        logger.error(msg)
                        raise RuntimeError(msg)

        return datasets

    def qa_file(self, sites=None, max_workers=None, chunks_per_worker=5):
        """
        QA/QC desired datasets in WTK .h5 file(s) using given sites.
        If sites is None compute min/mean/max using all sites. Compute
        in parallel with given number of workers or in serial if max_workers=1

        Parameters
        ----------
        sites : list | slice, optional
            Subset of sites to extract, by default None or all sites
        max_workers : None | int, optional
            Number of workers to use, if 1 run in serial, if None use all
            available cores, by default None
        chunks_per_worker : int, optional
            Number of chunks to extract on each worker, by default 5

        Returns
        -------
        qa : pandas.DataFrame
            Pandas DataFrame with min/mean/max for all desired datasets
        """
        qa = []
        for dset in self.datasets:
            qa.append(self.qa_dataset(self.wtk_h5, dset,
                                      sites=sites,
                                      max_workers=max_workers,
                                      chunks_per_worker=chunks_per_worker,
                                      res_cls=self.res_cls))

        return pd.concat(qa, axis=1)

    @classmethod
    def run(cls, wtk_h5, datasets=None, sites=None, max_workers=None,
            chunks_per_worker=5, out_fpath=None):
        """
        QA/QC desired datasets in WTK .h5 file(s) using given sites.
        If sites is None compute min/mean/max using all sites. Compute
        in parallel with given number of workers or in serial if max_workers=1.
        Save to out_fpath if desired.

        Parameters
        ----------
        sites : list | slice, optional
            Subset of sites to extract, by default None or all sites
        max_workers : None | int, optional
            Number of workers to use, if 1 run in serial, if None use all
            available cores, by default None
        chunks_per_worker : int, optional
            Number of chunks to extract on each worker, by default 5
        out_fpath : str, optional
            .csv file path to save QA/QC results to, by default None

        Returns
        -------
        qa_results : pandas.DataFrame
            Pandas DataFrame with min/mean/max for all desired datasets
        """
        qa = cls(wtk_h5, datasets=datasets)
        logger.info('Running QA/QC on {} in {}'.format(qa.datasets, wtk_h5))
        qa_results = qa.qa_file(sites=sites, max_workers=max_workers,
                                chunks_per_worker=chunks_per_worker)

        if out_fpath is not None:
            logger.info('Saving QA/QC results to {}'.format(out_fpath))
            qa_results.to_csv(out_fpath)

        return qa_results
