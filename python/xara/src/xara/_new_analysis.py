#===----------------------------------------------------------------------===//
#
#                                   xara
#                              https://xara.so
#
#===----------------------------------------------------------------------===//
#
# Copyright (c) 2025, OpenSees/Xara Developers
# All rights reserved.  No warranty, explicit or implicit, is provided.
#
# This source code is licensed under the BSD 2-Clause License.
# See LICENSE file or https://opensource.org/licenses/BSD-2-Clause
#===----------------------------------------------------------------------===//


class _AnalysisAggregate:
    def __init__(self, type, *args, **kwargs):
        self.type = type
        self._args = args
        self._kwargs = kwargs


    def __repr__(self):
        r = f"{self.type}"
        if self._args or self._kwargs:
            r += f"({', '.join(map(str, self._args))}"
            if self._kwargs:
                r += ", " + ", ".join(f"{k}={v}" for k, v in self._kwargs.items())
            r += ")"
        return r


class _Integrator(_AnalysisAggregate): pass 

class Test(_AnalysisAggregate): pass

class Constraints(_AnalysisAggregate): pass

class Numberer(_AnalysisAggregate): pass

class _LinearSystem(_AnalysisAggregate):
    def default_numberer(self):
        if self.type.lower() in {"umfpack", "mumps"}:
            return Numberer("Plain")
        return Numberer("RCM")

class _Algorithm(_AnalysisAggregate): pass


class LoadFactorControl(_Integrator):
    # Proportional
    # Displacemnt
    # Stiffness
    # Hypersphere
    # Hyperplane
    def __init__(self, type, *args, **kwargs):
        if type == "Proportional":
            type = "LoadControl"

        super().__init__(type, *args, **kwargs)

class StepSizeControl:
    # Iteration
    # Stiffness
    pass

class StepSignControl:
    pass

def _create_analysis_class(cls, arg):
    if isinstance(arg, str):
        return cls(arg)
    elif isinstance(arg, tuple):
        return cls(*arg)
    elif isinstance(arg, dict):
        return cls(**arg)
    elif isinstance(arg, cls):
        return arg
    else:
        raise TypeError(f"Invalid argument for {cls.__name__}: {arg}")


class _Analysis:
    def __init__(self, 
                 integrator, 
                 constraints, 
                 test, 
                 system, 
                 algorithm=None,
                 recover_algorithms=None,
                 numberer=None):

        if recover_algorithms is None:
            recover_algorithms = [
                # # _Algorithm("Newton", initial=True),
                # _Algorithm("KrylovNewton"),
                # _Algorithm("NewtonLineSearch"),
            ]
        if algorithm is None:
            algorithm = _Algorithm("Newton")
        
        self._algorithm = _create_analysis_class(_Algorithm, algorithm)
        self._recover_algorithms = [_create_analysis_class(_Algorithm, alg) for alg in recover_algorithms]
        self._integrator  = _create_analysis_class(_Integrator, integrator)
        self._constraints = _create_analysis_class(Constraints, constraints)
        self._test        = _create_analysis_class(Test, test) if test is not None else None

        if system is None:
            system = _LinearSystem("BandGeneral")
        self._system = _create_analysis_class(_LinearSystem, system)

        if numberer is None:
            numberer = self._system.default_numberer()
        self._numberer = _create_analysis_class(Numberer, numberer)

        self._initialized = False

    def _setup(self, algorithm=None):
        model = self._model
        model.system(self._system.type, 
                     *self._system._args, 
                     **self._system._kwargs)
        model.numberer(self._numberer.type)
        model.constraints(self._constraints.type,
                          *self._constraints._args, 
                         **self._constraints._kwargs)
        
        if self._test is not None:
            model.test(self._test.type,
                    *self._test._args,
                    **self._test._kwargs)

        if algorithm is None:
            algorithm = self._algorithm

        model.algorithm(algorithm.type, *algorithm._args, **algorithm._kwargs)

        # if algorithm is not None:
        #     model.algorithm(algorithm.type, *algorithm._args, **algorithm._kwargs)
        # else:
        #     model.algorithm("Newton")

        model.integrator(self._integrator.type, 
                         *self._integrator._args, 
                         **self._integrator._kwargs)

        # model.algorithm("Newton")

        # if self._test is not None:
        #     model.test(self._test.type,
        #             *self._test._args,
        #             **self._test._kwargs)

        model.analysis(self._analysis_kwd)

        self._initialized = True

    def __repr__(self):
        space = " " * (len(self.__class__.__name__) + 1)
        return (f"{self.__class__.__name__}(integrator={self._integrator},\n{space}"
                f"constraints={self._constraints},\n{space}"
                f"test={self._test}, \n{space}"
                f"system={self._system}, \n{space}"
                f"numberer={self._numberer})")


class StaticAnalysis(_Analysis):
    """
    Perform a static analysis on the model.


    Parameters
    ----------
    model : :py:class:`xara.Model`
        The structural model to analyze.
    control : :py:class:`xara.LoadFactorControl`, optional
        If None, defaults to ("Proportional", 1.0).
    system : str, optional
        The type of matrix storage to use for inverting the system stiffness. If None, defaults to ``"BandGeneral"``. For options, see :ref:`system`.
    test : tuple, optional
        A tuple specifying the convergence test type and its parameters. 
    constraints : str, optional
        The type of constraint handler to use. If None, defaults to ``"Plain"``.
    numberer : str, optional
        The type of numberer to use. If None, defaults to ``"RCM"``.

    """
    _valid_integrators = {
        "LoadControl", "DisplacementControl", "ArcLength", "ArcLength1", "MinUnbalDispNorm"
    }
    _analysis_kwd = "Static"
    
    def __init__(self, 
                 model, 
                 control=None, 
                 *,
                 system=None, 
                 test=None,
                 hooks=None,
                 constraints=None,
                 algorithm=None,
                 recover_algorithms=None,
                 ctrl_incr=None,
                 ctrl_iter=None,
                 numberer=None,
                 integrator=None):
        """Initialize the static analysis with the given model and options.

        """

        self._model = model
        if integrator is not None:
            if control is not None:
                raise ValueError("Cannot specify both 'integrator' and 'control'. Use 'control' to specify the integrator for static analysis.")
            control = integrator
        if control is None:
            control = LoadFactorControl("LoadControl", 1.0)

        if constraints is None:
            constraints = Constraints("Plain")

        if hooks is None:
            hooks = []
        self._hooks = hooks

        super().__init__(integrator=control, 
                         constraints=constraints, 
                         test=test,
                         algorithm=algorithm,
                         recover_algorithms=recover_algorithms,
                         system=system,
                         numberer=numberer)

        if self._integrator.type not in self._valid_integrators:
            raise ValueError(f"Invalid integrator type: {self._integrator.type}.")
    

    def analyze(self, steps: int =1, action=None):
        """
        Perform a sequence of static analysis steps on the model. 
        Each step increments 

        Parameters
        ----------
        steps : int, optional
            The number of analysis steps to perform. Default is 1.

        Returns
        -------
        int
            0 if the analysis completed successfully, otherwise raises a RuntimeError.
        
        Raises
        ------
        RuntimeError
            If the analysis did not complete successfully, an error message is raised with details from the model's error output.
        """
        model = self._model
        kwds = {}
        if action is not None:
            kwds["operation"] = action

        if not self._initialized:
            model.wipeAnalysis()
            self._setup()

        if model.analyze(steps) != 0:
            for alg in self._recover_algorithms:
                print("Attempting to recover from failure using algorithm: ", alg)
                # self._setup(algorithm=alg)
                model.algorithm(alg.type, *alg._args, **alg._kwargs)
                if model.analyze(steps) == 0:
                    print(f"Success, returning to {self._algorithm.type}.")
                    model.algorithm(self._algorithm.type, *self._algorithm._args, **self._algorithm._kwargs)
                    break
            else:
                raise RuntimeError("Analysis did not complete successfully.")

        for hook in self._hooks:
            hook(model)

        return 0


class TransientAnalysis(_Analysis):
    """
    Manage a transient analysis on the model by direct integration.

    Parameters
    ----------
    model : Model
        The structural model to be analyzed.
    integrator : Integrator, optional
        The time integration algorithm to use for the transient analysis. Default is "Newmark".
    system : System, optional
        The system of equations solver to use. Default is None.
    test : Test, optional
        The convergence test to use. Default is None.
    hooks : list of callables, optional
        A list of hook functions to be called after each analysis step. Default is an empty list.
    constraints : Constraints, optional
        The method by which to apply constraints in the model. Default is "Plain".
    """
    _analysis_kwd = "Transient"
    _valid_integrators = {
        "Newmark", "CentralDifference", "AlphaOS", "AlphaOSGeneralized",
        "GeneralizedAlpha", "WilsonTheta", "HHT", "ExplicitNewmark"
    }
    def __init__(self, 
                 model, 
                 integrator=None, 
                 system=None, 
                 test=None,
                 numberer=None,
                 hooks=None,
                 constraints=None):

        self._model = model
        if integrator is None:
            integrator = _Integrator("Newmark", 0.5, 0.25)

        if constraints is None:
            constraints = Constraints("Plain")

        if hooks is None:
            hooks = []
        self._hooks = hooks

        super().__init__(integrator=integrator, 
                         constraints=constraints, 
                         test=test, 
                         numberer=numberer,
                         system=system)
    
    
    def analyze(self, steps: int, dt: float):
        model = self._model

        if not self._initialized:
            model.wipeAnalysis()
            self._setup()

        if model.analyze(steps, dt) != 0:
            raise RuntimeError("Analysis did not complete successfully.")

        for hook in self._hooks:
            hook(model)
        return 0


class FrequencyAnalysis:
    def __init__(self, model, n, solver=None, constraints=None):
        self._model = model
        self._n_modes = n

        if constraints is None:
            constraints = "Transformation"

        self._solver = solver

    def analyze(self):
        model = self._model
        if model.eigen(self._n_modes) != 0:
            raise RuntimeError("Analysis did not complete successfully.")
