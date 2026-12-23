.. seekrflow documentation master file, created by
   sphinx-quickstart on Thu Mar 15 13:55:56 2018.
   You can adapt this file completely to your liking, but it should at least
   contain the root `toctree` directive.

Welcome to seekrflow's documentation
=========================================================

Seekrflow is a workflow management system for molecular simulations using seekr. 
It automates the complex process of setting up, running, and analyzing molecular 
kinetics calculations.

**Key Features:**

- Automated workflow from system parameterization to running simulations
- Seekr stages may be run locally or on remote high-performance computing resources
- Automatically parameterize a molecular system with a standard force field (if you dare!)
- API may be used for batch seekr job creation and submission

.. grid:: 1 1 2 2

    .. grid-item-card:: Getting Started
      :margin: 0 3 0 0
      
      Install seekrflow and get up and running quickly with a basic example.

      .. button-link:: ./getting_started.html
         :color: primary
         :outline:
         :expand:

         To the Getting Started Guide

      

    .. grid-item-card:: Tutorials
      :margin: 0 3 0 0
      
      Step-by-step tutorials covering common workflows and advanced features.

      .. button-link:: ./tutorials.html
         :color: primary
         :outline:
         :expand:

         To the Tutorials

      

    .. grid-item-card::  User Guide
      :margin: 0 3 0 0
      
      Comprehensive guide covering all aspects of using seekrflow.

      .. button-link:: ./user_guide.html
         :color: primary
         :outline:
         :expand:

         To the User Guide
      
      

    .. grid-item-card:: API Reference
      :margin: 0 3 0 0
      
      Complete technical reference for all modules, classes, and functions.

      .. button-link:: ./api.html
         :color: primary
         :outline:
         :expand:

         To the API Reference

      

    .. grid-item-card::  Developer Guide
      :margin: 0 3 0 0
      
      Learn how to contribute to seekrflow and extend its functionality.

      .. button-link:: ./developer_guide.html
         :color: primary
         :outline:
         :expand:

         To the Developer Guide

Quick Start Example
===================

Once seekrflow and seekr are installed, a full example workflow 
requires only a PDB files containing a protein and a bound ligand, a 
configuration JSON file, and the resname of the ligand. The example can be 
run with the following commands:

.. code-block:: bash

  mamba activate SEEKRFLOW_PARAM
  python ~/seekrflow/seekrflow/parameterize.py seekrflow.json
  mamba deactivate
  mamba activate SEEKR
  python ~/seekrflow/seekrflow/prepare.py seekrflow.json
  python ~/seekrflow/seekrflow/check.py seekrflow.json
  python ~/seekrflow/seekrflow/client.py run -i seekrflow.json -o seekrflow_output.json -c seekrflow_control.json

Then, in a different terminal, run the user interface to see the job progress and control the job:

.. code-block:: bash

  mamba activate SEEKR
  python ~/seekrflow/seekrflow/tui.py seekrflow_control.json seekrflow_output.json

And when the job is finished:

.. code-block:: bash

  python ~/seekrflow/seekrflow/check.py seekrflow.json
  python ~/seekr/seekr/analyze.py work/root/model.json

For detailed installation instructions, see the :doc:`getting_started` guide.

.. toctree::
   :maxdepth: 2
   :hidden:
   :titlesonly:

   getting_started
   tutorials
   user_guide
   api
   developer_guide

