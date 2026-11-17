# PastraStack

A planned Python pipeline for lucky imaging from FITS cubes, where each layer is an exposure.

The intended workflow is to identify shared anchors, align exposures, rank them by Strehl ratio, and stack selected quality groups as well as all exposures. The planned one-call interface will return a result whose `lucky_image` attribute contains the stack of the top 5% of exposures.

The project is in its initial setup stage; the pipeline is not implemented yet. PastraStack is a working name.
