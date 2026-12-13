.. include:: /include.rst_

.. _L04_FirstCase:

Hydrothermal convection test case
====================================

Prepare case files
------------------
To get started we will run the **Regular2DBox** case from the cookbooks of |foam|. This cookbook simulates a simple hydrothermal convection cell, driven by a Gaussian-shaped temperature distribution at the bottom boundary.

Copy the case into your shared working directory. Do this in a terminal inside the container:

.. code-block:: bash
    :name: lst:cp2dBoxToWorkDir

    cd $HOME/HydrothermalFoam_runs
    cp -r $HOME/HydrothermalFoam/tutorials/cookbooks/2d/Regular2DBox .
    cd Regular2DBox

Check out the directory structure shown in :numref:`lst:2dbox:tree`.

.. code-block:: bash
    :linenos:
    :emphasize-lines: 3-5,10-11
    :name: lst:2dbox:tree
    :caption: File tree structure of the Regular2DBox case.

    .
    |-- 0
    |   |-- T
    |   |-- p
    |   `-- permeability
    |-- clean.sh
    |-- constant
    |   |-- g
    |   |-- thermophysicalProperties
    |   |-- transportProperties
    |   `-- xThermoProperties
    |-- extractPlumeT.sh
    |-- plot_probes.gnuplot
    |-- run.sh
    `-- system
        |-- blockMeshDict
        |-- controlDict
        |-- fvSchemes
        |-- fvSolution
        `-- sampleDict

The 0 directory now has entries for T (temperature) and p (pressure), our new primary variables, and for permeability, which we will discuss later. Velocity is not a primary variable anymore: the solver computes it from Darcy's law.

.. tip::
    Most OpenFOAM cases include scripts like :code:`run.sh` and :code:`clean.sh`. The :code:`run.sh` script is a good starting point for "understanding" a case. It lists all commands that have to be executed (e.g. meshing, setting of properties, etc.) to run a case. The :code:`clean.sh` script cleans up the case and deletes e.g. the mesh and all output directories. Have a look into these files and see if you understand them!

The 0 directory contains all initial and boundary conditions, the system folder contains all controlling parameter files, and the constant folder contains constant properties like the mesh - which we will create next.

Fluid and rock properties
-------------------------
The fluid properties (density, viscosity, heat capacity, ...) are computed from an equation of state. :code:`HTFoam` uses xThermo, our implementation of the H\ :sub:`2`\ O-NaCl equation of state by :cite:`Driesner2007`. It is set up in :code:`constant/xThermoProperties`:

.. code-block:: foam

    fluid H2O-NaCl; //H2O, H2O-NaCl
    backend IAPS84; //IAPS84, IAPWS95, IAPWS95_CoolProp

    H2O-NaCl
    {
        constX 0.0; //mass fraction of NaCl in fluid (0 for pure H2O)
    }

:code:`constX 0.0` means that the fluid contains no salt, so we model pure water.

The properties of the rock are set in :code:`constant/transportProperties`:

.. code-block:: foam

    porosity porosity [0 0 0 0 0 0 0] 0.1;
    kr kr [1 1 -3 -1 0 0 0] 1.5;
    cp_rock cp_rock [0 2 -2 -1 0 0 0] 880;
    rho_rock rho_rock [1 -3 0 0 0 0 0] 3000;
    DC DC [0 2 -1 0 0 0 0] 0;

These are the porosity, the thermal conductivity of the rock (W/m/K), its specific heat (J/kg/K), and its density (kg/m\ :sup:`3`). :code:`DC` is not used in this case. The file :code:`constant/thermophysicalProperties` is a leftover from an older version of the solver; :code:`HTFoam` does not read it.

Mesh generation
---------------

The case is run on a simple 2-D box geometry: 2000 m wide, from 3500 m to 2500 m below sea level, with 100 × 50 cells. The mesh is built using :code:`blockMesh`, just like in the lecture on cavity flow. Look at :code:`system/blockMeshDict` and check that you still understand the structure. Afterwards, you can create the mesh:

.. code-block:: bash 

    blockMesh

After making the mesh, create the dummy file :code:`a.foam`,

.. code-block:: bash

    touch a.foam

and open it in ParaView on your computer, from your course folder under :code:`HydrothermalFoam_runs/Regular2DBox`.

        
Boundary conditions
-------------------

Next we look at the boundary conditions. Open the file T inside the 0 directory:

.. code-block:: bash 

    code 0/T

.. code-block:: foam 
    :linenos:
    :emphasize-lines: 17, 29,35,41-52
    :name: lst:2dbox:bc
    :caption: Boundary conditions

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
        class       volScalarField;
        object      T;
    }
    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    dimensions      [0 0 0 1 0 0 0];

    internalField   uniform 278.15;     //278.15 K = 5 C

    boundaryField
    {
        left
        {
            type            zeroGradient;
        }
        right
        {
            type            zeroGradient;
        }
        top
        {
            //type            fixedValue;
            //value           uniform 273.15;
            type            inletOutlet;
            phi                     phi;
            inletValue      uniform 278.15;
        }
        bottom
        {
            type            codedFixedValue;
            value           uniform 873.15; 
            name            gaussShapeT;
            code            #{
                                scalarField x(this->patch().Cf().component(0)); 
                                double wGauss=200;
                                double x0=1000;
                                double Tmin=573;
                                double Tmax=873.15;
                                scalarField T(Tmin+(Tmax-Tmin)*exp(-(x-x0)*(x-x0)/(2*wGauss*wGauss)));
                                operator==(T);
                            #};
        }
        frontAndBack
        {
            type            empty;
        }
    }

    // ************************************************************************* //

The boundary conditions are again set for the patches that were defined in the blockMeshDict. Notice how the sides are insulating (zeroGradient). The top has a boundary condition called inletOutlet: where fluid flows in, it sets the temperature of the inflowing water (recharge of cold seawater, 5 °C); where fluid flows out, it uses zeroGradient (free venting of hot fluid). The bottom boundary condition is special, it is set to codedFixedValue. The codedFixedValue BC allows "programming" a boundary condition on the fly. Here a Gaussian-shaped temperature distribution is programmed, with 600 °C in the middle (:code:`x0=1000`) and 300 °C far away from it. Note that :code:`x(this->patch().Cf().component(0))` is the x-coordinate of each FV face of the patch "bottom". 

Units are set by the dimensions keyword. The entries refer to the standard SI units [kg m s K mol A cd]. The one in the fourth column means that the defined property has units of Kelvin.

We also need to set boundary conditions for pressure.

.. code-block:: bash 

    code 0/p

.. code-block:: foam 
    :linenos:
    :emphasize-lines: 17, 33
    :name: lst:2dbox:bc_p
    :caption: Boundary conditions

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
        class       volScalarField;
        object      p;
    }
    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    dimensions      [1 -1 -2 0 0 0 0];

    internalField   uniform 300e5;

    boundaryField
    {
        left
        {
            type            noFlux;
        }
        right
        {
            type            noFlux;
        }
        top
        {
            type            submarinePressure;
            value           uniform 300e5;
        }
        bottom
        {
            type            noFlux;
        }
        frontAndBack
        {
            type            empty;
        }
    }

    // ************************************************************************* //

The :code:`noFlux` boundary condition sets the pressure gradient such that no fluid flows through the boundary: in the vertical direction, this is the hydrostatic gradient, not zero. The :code:`submarinePressure` boundary condition is provided by |foam| and sets the pressure according to water depth, :math:`p = p_{atm} + \rho_{sw} g h`. At the top of our box, 2500 m below sea level, this is about 250 bar. We will discuss the special boundary conditions in more detail later.


Permeability
--------------------

In hydrothermal convection simulations, the fluid properties are given by the equation of state (details on this in the next lecture). What we need to set are the rock properties. Porosity, density, specific heat and thermal conductivity are set in :code:`constant/transportProperties` (see above). Permeability is treated as a field, i.e. it can have a different value in every cell, and is therefore set in the 0 directory.

.. code-block:: bash 

    code 0/permeability

.. code-block:: foam 
    :linenos:
    :emphasize-lines: 18
    :name: lst:2dbox:perm
    :caption: Permeability on hydrothermal flow simulations.

    /*--------------------------------*- C++ -*----------------------------------*\
    | =========                 |                                                 |
    | \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
    |  \\    /   O peration     | Version:  5.0                                   |
    |   \\  /    A nd           | Web:      www.OpenFOAM.org                      |
    |    \\/     M anipulation  |                                                 |
    \*---------------------------------------------------------------------------*/
    FoamFile
    {
        version     2.0;
        format      ascii;
        class       volScalarField;
        location    "0";
        object      permeability;
    }
    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    dimensions      [0 2 0 0 0 0 0];

    internalField   uniform 1e-14;

Again, check that you understand the units, which here add up to m\ :sup:`2`.


Case control
------------

Finally, we need to set some control parameters like the time step, run time, and output writing. These kind of parameters are set in :code:`system/controlDict`. Open it and explore the values.

.. code-block:: bash

    code system/controlDict

.. code-block:: foam
    :linenos:
    :emphasize-lines: 16,20-26,36
    :name: lst:2dbox:cdict
    :caption: controlDict of the Regular2DBox case.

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
        object      controlDict;
    }

    application HTFoam;
    startFrom startTime;
    startTime 0;
    stopAt endTime;
    endTime 23654400000;   // 750 years
    deltaT 43200000;  // 500 days initial time step
    adjustTimeStep yes;
    maxCo           0.5;
    maxDeltaT       86400000;
    writeControl adjustableRunTime;
    writeInterval 315576000; // 10 years
    purgeWrite 0;
    writeFormat ascii;
    writePrecision 6;
    writeCompression off;
    timeFormat general;
    timePrecision 14;
    runTimeModifiable true;
    libs
    (
        "libHydrothermalBoundaryConditions.so"
    );

The solver is called :code:`HTFoam`. All times are given in seconds: the model runs for 750 years and writes results every 10 years. In contrast to the cavity case, the time step is not fixed: with :code:`adjustTimeStep yes`, the solver chooses the time step itself, so that the Courant number stays below :code:`maxCo` and the time step stays below :code:`maxDeltaT` (1000 days). In addition, we are including the library :code:`libHydrothermalBoundaryConditions.so`, which provides the special boundary conditions for submarine hydrothermal flow, like :code:`noFlux` and :code:`submarinePressure`.

Running the case
----------------
Now we are finally ready to run our first test case. Have a look at :code:`run.sh`; it runs :code:`blockMesh` and the solver. Run it in the container:

.. code-block:: bash

    ./run.sh

The run takes a few minutes (about 3 minutes on a recent laptop). You can watch the progress with :code:`tail -f log.HTFoam` (stop it with CTRL + C). Notice how several directories are appearing, which contain the intermediate results; their names are the model times in seconds. You can postprocess the case by simply opening the :code:`a.foam` file in ParaView.

.. figure:: /_figures/RegularBox2D.*
   :align: center
   :name: fig:Regular2DBox_fig

   Results of the Regular2DBox example calculation: temperature, Darcy velocity (arrows) and streamlines.

