"""The one place where the PhyloTracer version is written.

``pyproject.toml`` reads it from here (``[tool.setuptools.dynamic]``), and the
package, the command-line banner, ``PhyloTracer --version`` and ``run_info.json``
import it. ``CITATION.cff``, ``Dockerfile``, ``docs/conf.py`` and the README
badge repeat the number as text; ``tests/test_release_provenance.py`` fails when
one of them differs.
"""

__version__ = "1.2.0.dev1"
