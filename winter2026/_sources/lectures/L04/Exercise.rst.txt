.. include:: /include.rst_

.. _L04_Exercise:

Exercises
=========
In this exercise we will investigate how permeability contrasts affect hydrothermal flow and vent temperatures. We will first modify the Regular2DBox case to have a constant temperature boundary condition at the bottom, and afterwards add a second layer to our mesh, so that we can explore permeability contrasts.

Constant temperature 1-layer system
-----------------------------------
.. admonition:: What's needed for the constant temperature case?

    - make a copy of the case directory, e.g. :code:`cp -r Regular2DBox Regular2DBox_constT`
    - change the temperature boundary condition at the bottom to a constant temperature of 600 °C. Replace the whole :code:`codedFixedValue` entry with:

      .. code-block:: foam

          bottom
          {
              type            fixedValue;
              value           uniform 873.15;
          }

    - run the case (about 5 minutes) and look at the results in ParaView. How do the plumes form, and how does the flow pattern change with time? Compare it with the Gaussian-shaped heat source.

.. figure:: /_figures/RegularBox2D_constantT.*
   :align: center
   :name: fig:RegularBox2D_constantT_fig

   Constant temperature boundary condition.

Constant temperature 2-layer system
------------------------------------
Now we will explore permeability contrasts!

.. admonition:: What's needed for the two-layer case?

    - make a copy of the 1-layer case directory
    - change the mesh to have two layers, each 500 m thick: a lower layer from 3000 m to 2500 m depth and an upper layer from 2500 m to 2000 m depth
    - assign different permeabilities to the two layers: 10\ :sup:`-14` m\ :sup:`2` in the lower and 10\ :sup:`-13` m\ :sup:`2` in the upper layer
    - change the bottom temperature to 1000 °C


Change the mesh
^^^^^^^^^^^^^^^

Remember how the vertex numbering is done! If you don't, check the info box.

.. figure:: /_figures/exercise_2layer.*
   :align: center
   :name: fig:exercise_2layer_fig

   Starting point for the two layer system.

The easiest way is to start with the blockMeshDict file of the 1-layer case and then add a second layer on top. A good way of getting this right is to draw the box with the vertex numbers on paper and then add the vertices to the blockMeshDict file. You need four additional vertices (8 to 11) for the top layer. Notice how we give the names :code:`layer_bot` and :code:`layer_top` to the two blocks; these names become cell zones, which we use below to assign the permeabilities. Use 25 cells in the vertical direction for each layer (not 15 and 25 as in the figure), so that all cells have the same size (20 m × 20 m).

Then update the patches in the :code:`boundary` section: :code:`left`, :code:`right` and :code:`frontAndBack` now consist of faces from both blocks, and :code:`top` is the top face of the upper block. Run :code:`blockMesh` and :code:`checkMesh`, and look at the mesh in ParaView before you continue.

.. admonition:: Order of vertices

    .. figure:: /_figures/vertices_order.*
        :align: center
        :name: fig:vertices_order_fig


    The OpenFoam documentation provides a nice description of the vertices ordering.
    
    * the axis origin is the first entry in the block definition, vertex 0 in our example
    * the x direction is described by moving from vertex 0 to vertex 1
    * the y direction is described by moving from vertex 1 to vertex 2
    * vertices 0, 1, 2, 3 define the plane z = 0
    * vertex 4 is found by moving from vertex 0 in the z direction
    * vertices 5,6 and 7 are similarly found by moving in the z direction from vertices 1,2 and 3 respectively.

Next, boundary patches are defined and labeled in the blockMeshDict. Also here care must be taken to provide the vertices in a consistent order (right-hand coordinate system). Two easy ways to remember this are:

    * apply the right-hand rule, which means if the thumb of your right hand points to the outside of a face, the numbering has to follow your fingers.

    * or, looking onto a face and starting from any vertex, the numbering has to be counter-clockwise.


.. _L04_properties:

Assign properties
^^^^^^^^^^^^^^^^^

Next we need to set the permeability for the different zones. This can be achieved with the :code:`setFields` tool. The :code:`setFields` tool requires a dictionary file :code:`setFieldsDict` that tells it what to do. This file resides in the system folder. Here is a possible listing, just copy it and save it as :code:`system/setFieldsDict`. All cells first get the default value, and then the cells in the region get the value of the upper layer.

.. tab:: zoneToCell 

    .. code-block:: foam 
        :linenos:
        :emphasize-lines: 24-34
        :name: lst:2dbox:setfdict
        :caption: Use the setFieldsDict to assign different permeabilities.

        /*--------------------------------*- C++ -*----------------------------------*\
        | =========                 |                                                 |
        | \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
        |  \\    /   O peration     | Version:  5                                     |
        |   \\  /    A nd           | Web:      www.OpenFOAM.org                      |
        |    \\/     M anipulation  |                                                 |
        \*---------------------------------------------------------------------------*/
        FoamFile
        {
            version     2.0;
            format      ascii;
            class       dictionary;
            location    "system";
            object      setFieldsDict;
        }
        // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


        defaultFieldValues
        (
            volScalarFieldValue permeability 1e-14
        );

        regions
        (
            zoneToCell
            {
                zone layer_top;
                fieldValues
                (
                    volScalarFieldValue permeability 1e-13
                );
            }
        );

        // ************************************************************************* //

.. tab:: boxToCell 

    .. code-block:: foam 
        :linenos:
        :emphasize-lines: 24-34
        :name: lst:2dbox:boxToCell
        :caption: Use boxToCell to simply set permeability for two-layer model.

        /*--------------------------------*- C++ -*----------------------------------*\
        | =========                 |                                                 |
        | \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
        |  \\    /   O peration     | Version:  5                                     |
        |   \\  /    A nd           | Web:      www.OpenFOAM.org                      |
        |    \\/     M anipulation  |                                                 |
        \*---------------------------------------------------------------------------*/
        FoamFile
        {
            version     2.0;
            format      ascii;
            class       dictionary;
            location    "system";
            object      setFieldsDict;
        }
        // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


        defaultFieldValues
        (
            volScalarFieldValue permeability 1e-14
        );

        regions
        (
            boxToCell
            {
                box (0 -2500 0) (2000 -2000 100); //(xmin,ymin,zmin) (xmax,ymax,zmax)
                fieldValues
                (
                    volScalarFieldValue permeability 1e-13
                );
            }
        );

        // ************************************************************************* //



.. tip::

    Alternatively, you can set the permeability of the two layers with :code:`boxToCell` (see :numref:`lst:2dbox:boxToCell`). It selects all cells whose centres lie inside the box, so it also works on a mesh with only one block and no cell zones.

Run the case
^^^^^^^^^^^^^^^^^
Now we are using the :code:`setFields` utility to set the permeability. :code:`setFields` overwrites the file :code:`0/permeability` with one value per cell. To keep the original file, rename it first:

.. code-block:: bash

    mv 0/permeability 0/permeability.orig

Then change the :code:`run.sh` script, so that it copies the original file back and runs :code:`setFields` before the solver:

.. code-block:: bash 
    :linenos:
    :emphasize-lines: 11-12
    :name: lst:2dbox:setrun
    :caption: Modified run.sh file that also includes the setFields command.

    #!/bin/sh
    cd ${0%/*} || exit 1    # Run from this directory

    # Source tutorial run functions
    . $WM_PROJECT_DIR/bin/tools/RunFunctions

    application=`getApplication`

    ./clean.sh
    runApplication blockMesh
    cp 0/permeability.orig 0/permeability
    runApplication setFields
    runApplication $application


Run the case with :code:`./run.sh` and open it in ParaView. The run takes about 8 to 10 minutes, because the hotter fluid flows faster and the time step becomes smaller. Compare the vent temperatures with those of the 1-layer case.

.. tip::
    Why the extra copy? :code:`setFields` writes one value per cell into :code:`0/permeability`, so this file only fits the mesh it was made for. If you later change the mesh, the old file no longer fits and the case breaks. Compare :code:`0/permeability.orig` and :code:`0/permeability` after running :code:`setFields`. Always edit :code:`permeability.orig`; :code:`run.sh` makes a fresh copy every time.

.. only:: html

   Results of the two layer model. The highly permeable upper layer results in cold fluid entrainment and cooling due to mixing.

   .. raw:: html

      <video width=100% autoplay muted controls loop>
         <source src="../../_static/video/layered_movie.mp4" type="video/mp4">
         Your browser does not support HTML video.
      </video>
