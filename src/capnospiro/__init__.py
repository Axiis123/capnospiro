"""capnospiro: capnogram adjustment equations, age/sex centiles and an airflow-obstruction case-finding flag from the
routine anaesthesia sidestream capnogram (VitalDB, equation set v1.1: 3,562 adults with no documented abnormality, NDA).

NDA is the VitalDB ``preop_pft`` value "Normal", which was also given to patients with no pulmonary function test on
record. ``reference`` and ``normal`` in file, function and output names are code names: the equations and centiles are
not reference values for healthy lungs."""
from .api import assess_array, assess_case
from .features import breath_features, segment_breaths
from .reference import active_reference, centile_line, centiles, reference_set, use_reference, zscores

__version__ = '1.1.0'
__all__ = ['assess_array', 'assess_case', 'breath_features', 'segment_breaths', 'centile_line', 'centiles',
           'reference_set', 'use_reference', 'active_reference', 'zscores', '__version__']
