Installation
============

Use **Python 3.12**. Install from a matching GitHub source archive so that
the command line, manual and bundled examples refer to the same version.
The tree drawing commands also require PyQt5. Commands that only write
tables or Newick trees can run without it.

Get the source
--------------

Clone the **v1.1.2** tag for the release. For a development build, substitute
``--branch main``. Record the commit from ``git rev-parse HEAD`` because the
version number alone may refer to more than one revision.

.. code-block:: bash

   git clone --depth 1 --branch v1.1.2 https://github.com/YiyongZhao/PhyloTracer.git
   cd PhyloTracer
   git rev-parse HEAD

Alternatively, download the complete source ZIP from the
`v1.1.2 release <https://github.com/YiyongZhao/PhyloTracer/releases/tag/v1.1.2>`__.
Extract the complete archive and open a terminal in its root directory.
You should see ``pyproject.toml`` and ``example_data/``. The examples
share files across folders, so keep the directory structure intact.

Install with Conda
------------------

To use the supplied dependency list, run the following from the source directory.

.. code-block:: bash

   conda env create -f environment.yml
   conda activate PhyloTracer
   python -m pip install .
   PhyloTracer --version

The environment file installs PyQt5. The final installation step installs
the CLI itself. Use a fresh environment if another copy is already installed.

Install with pip
----------------

Alternatively, use a Python 3.12 virtual environment. On macOS or Linux
the following commands include the optional tree drawing tools.

.. code-block:: bash

   python3.12 -m venv .venv
   source .venv/bin/activate
   python -m pip install --upgrade pip
   python -m pip install ".[viz]"
   PhyloTracer --version
   PhyloTracer GD_Detector --help

For an analysis-only environment use ``python -m pip install .``.
You can add visualization support later by running ``python -m pip install ".[viz]"``
from the same source directory. See :doc:`workflows` for your first run.

Build a Docker image
--------------------

The supplied Dockerfile uses a pinned base image and ``environment.lock.yml``.
Mount the full source directory so relative paths in the examples still resolve.

.. code-block:: bash

   docker build -t phylotracer:1.1.2 .
   docker run --rm -v "$PWD":/data phylotracer:1.1.2 --version

Troubleshooting
---------------

**Command missing or wrong version.** Confirm that ``python -m pip show PhyloTracer``
and ``command -v PhyloTracer`` point to the same environment. An editable
installation may use a different checkout. Check the version with ``PhyloTracer --version``.

**Missing cgi module.** The tree library ete3 uses the Python ``cgi`` module.
Create a Python 3.12 environment before installing PhyloTracer.

**Missing tree drawing components.** If ete3 cannot import ``NodeStyle`` or
``TreeStyle``, check that PyQt5 is installed in the active environment.
On headless Linux the CLI selects the offscreen Qt backend if no platform
is set. Use a clean environment with a single Qt installation. Mixing system,
Conda and pip font libraries can prevent plugin loading.

**An example reports missing trees.** Paths inside a tree list start at the
location of that list. Download the complete example directory before running
the commands from the root of the source archive.
