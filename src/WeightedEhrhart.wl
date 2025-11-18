BeginPackage["WeightedEhrhart`"];

ParametricWeightedIntegerPointCount::usage = "ParametricWeightedIntegerPointCount[A, b0, w, opts] builds the polynomial formula in the right-hand sides b for the weighted lattice-point count over the smooth polytope {x : A.x \[LessEqual] b}.";
WeightedEhrhartPolynomial::usage = "WeightedEhrhartPolynomial[result] or WeightedEhrhartPolynomial[A, b0, w] returns the weighted Ehrhart polynomial in the dilation parameter t.";
EvaluateParametricCount::usage = "EvaluateParametricCount[result, values] substitutes the parameter values into the polynomial returned by ParametricWeightedIntegerPointCount.";
ToddOperator::usage = "ToddOperator[expr, vars] applies the (multi-variate) Todd operator with respect to the perturbation variables vars.";
WeightedHStarPolynomial::usage = "WeightedHStarPolynomial[result] or WeightedHStarPolynomial[A, b0, w] returns the weighted h^*-polynomial h_{P,w}^*(z).";
WeightedHStarDilateAnalysis::usage = "WeightedHStarDilateAnalysis[result, baseValues, dilates] studies h^*_{rP,w}(z) for the supplied scales r.";
ParametricWeightedIntegerPointCountAlgorithm::usage = "ParametricWeightedIntegerPointCountAlgorithm[A, b0, w] returns an association describing the three steps of Algorithm 1 (triangulation, integration, Todd application) together with the final polynomial.";
WeightedHStarPositivityRegion::usage = "WeightedHStarPositivityRegion[result, baseValues, weightParameters] returns the inequalities on the weight parameters that ensure nonnegative weighted h^* coefficients.";
WeightedHStarImageSpace::usage = "WeightedHStarImageSpace[result, baseValues, weightParameters] returns the linear map and rank describing the image L_{P,m} of the weight-to-h^* transformation.";
WeightedHStarSignPatterns::usage = "WeightedHStarSignPatterns[result, baseValues, weightParameters, parameterSamples] evaluates $h^*$ for each parameter sample and records the coefficient sign patterns.";

Begin["`Private`"];

ParametricWeightedIntegerPointCount::dim = "The matrix A must have dimensions {n, d} with length[b0] == n.";
ParametricWeightedIntegerPointCount::weight = "The weight must be a polynomial in d variables, provided either as a pure Function or via the WeightVariables option.";
ParametricWeightedIntegerPointCount::inhom = "The weight must be homogeneous; encountered degrees `1`";
ParametricWeightedIntegerPointCount::novtx = "No vertices were detected for the supplied polytope.";
ParametricWeightedIntegerPointCount::simplices = "Failed to build a triangulation for the supplied polytope.";
EvaluateParametricCount::params = "Expected `1` parameter values for substitution.";
WeightedEhrhartPolynomial::assoc = "WeightedEhrhartPolynomial received an association without a parametric polynomial.";
WeightedHStarPolynomial::dim = "Unable to determine the polytope dimension and weight degree needed for the weighted h^* computation.";
WeightedHStarDilateAnalysis::params = "Expected `1` parameter values for the base right-hand side.";
ParametricWeightedIntegerPointCountAlgorithm::assoc = "ParametricWeightedIntegerPointCountAlgorithm requires a successful call to ParametricWeightedIntegerPointCount.";
WeightedHStarPositivityRegion::params = "Expected `1` parameter values for the base right-hand side.";
WeightedHStarImageSpace::params = "Expected `1` parameter values for the base right-hand side.";
WeightedHStarSignPatterns::params = "Expected `1` parameter values for the base right-hand side.";

Options[ParametricWeightedIntegerPointCount] = {
    "ParameterSymbols" -> Automatic,
    "PerturbationSymbols" -> Automatic,
    "WeightVariables" -> Automatic,
    "WorkingPrecision" -> 40,
    "TriangulationJitter" -> 10^-6,
    "SimplifyResult" -> True
};

Options[WeightedEhrhartPolynomial] = {"ScaleSymbol" -> Symbol["t"]};
Options[WeightedHStarPolynomial] = {"SeriesVariable" -> Symbol["z"]};
Options[WeightedHStarDilateAnalysis] = {
    "WorkingPrecision" -> 50,
    "RootTolerance" -> 10^-8
};

ParametricWeightedIntegerPointCount[A_List?MatrixQ, b0_List, weight_, opts : OptionsPattern[]] := Module[
    {
        dims, n, d, bSymbols, hSymbols, weightData, weightExpr, weightVars, weightDegree,
        vertexData, vertexCoords, vertexFacets, symbolicVertices, workingPrec, jitter,
        simplices, simplexData, integralExpr, toddExpr, polynomial, simplifyQ
    },
    dims = Dimensions[A];
    If[Length[dims] != 2, Message[ParametricWeightedIntegerPointCount::dim]; Return[$Failed]];
    {n, d} = dims;
    If[Length[b0] =!= n, Message[ParametricWeightedIntegerPointCount::dim]; Return[$Failed]];
    bSymbols = resolveSymbolList[OptionValue["ParameterSymbols"], n, "b"];
    hSymbols = resolveSymbolList[OptionValue["PerturbationSymbols"], n, "h"];
    If[bSymbols === $Failed || hSymbols === $Failed, Return[$Failed]];
    weightData = normalizeWeight[weight, OptionValue["WeightVariables"], d];
    If[weightData === $Failed, Return[$Failed]];
    {weightExpr, weightVars, weightDegree} = weightData;
    vertexData = enumerateVertices[A, b0, d];
    If[vertexData === $Failed, Return[$Failed]];
    {vertexCoords, vertexFacets} = vertexData;
    If[vertexCoords === {} || vertexFacets === {}, Message[ParametricWeightedIntegerPointCount::novtx]; Return[$Failed]];
    symbolicVertices = buildSymbolicVertices[A, vertexFacets, bSymbols, hSymbols];
    workingPrec = OptionValue["WorkingPrecision"];
    jitter = OptionValue["TriangulationJitter"];
    simplices = triangulateWithDelaunay[vertexCoords, d, workingPrec, jitter];
    If[simplices === $Failed || simplices === {}, Message[ParametricWeightedIntegerPointCount::simplices]; Return[$Failed]];
    simplexData = buildSimplexData[simplices, vertexCoords];
    integralExpr = Total[
        SimplexIntegralPolynomial[
            symbolicVertices[[#[["Vertices"]]]],
            #["Orientation"],
            weightExpr,
            weightVars,
            weightDegree
        ] & /@ simplexData
    ];
    toddExpr = ToddOperator[integralExpr, hSymbols];
    polynomial = Expand[toddExpr /. Thread[hSymbols -> 0]];
    simplifyQ = TrueQ[OptionValue["SimplifyResult"]];
    If[simplifyQ, polynomial = Expand[Simplify[polynomial]]];
    <|
        "Polynomial" -> polynomial,
        "ParameterSymbols" -> bSymbols,
        "PerturbationSymbols" -> hSymbols,
        "WeightExpression" -> weightExpr,
        "WeightDegree" -> weightDegree,
        "Dimension" -> d,
        "Vertices" -> buildVertexAssociations[vertexCoords, vertexFacets, symbolicVertices],
        "Simplices" -> simplexData,
        "IntegralBeforeTodd" -> integralExpr
    |>
];

ParametricWeightedIntegerPointCount[___] := (Message[ParametricWeightedIntegerPointCount::dim]; $Failed);

WeightedEhrhartPolynomial[assoc_Association, opts : OptionsPattern[]] := Module[
    {t, params, expr, ehrhart},
    If[! KeyExistsQ[assoc, "Polynomial"] || ! KeyExistsQ[assoc, "ParameterSymbols"],
        Message[WeightedEhrhartPolynomial::assoc]; Return[$Failed]
    ];
    t = OptionValue["ScaleSymbol"];
    params = assoc["ParameterSymbols"];
    expr = assoc["Polynomial"];
    ehrhart = Expand[expr /. Thread[params -> t*params]];
    <|
        "Polynomial" -> ehrhart,
        "ScaleSymbol" -> t,
        "ParameterSymbols" -> params,
        "ParametricResult" -> assoc,
        "Dimension" -> Lookup[assoc, "Dimension", Missing["KeyAbsent", "Dimension"]],
        "WeightDegree" -> Lookup[assoc, "WeightDegree", Missing["KeyAbsent", "WeightDegree"]]
    |>
];

WeightedEhrhartPolynomial[A_List?MatrixQ, b0_List, weight_, opts : OptionsPattern[]] := Module[
    {assoc, scale, remaining},
    scale = OptionValue["ScaleSymbol"];
    remaining = FilterRules[{opts}, Options[ParametricWeightedIntegerPointCount]];
    assoc = ParametricWeightedIntegerPointCount[A, b0, weight, Sequence @@ remaining];
    If[assoc === $Failed, Return[$Failed]];
    WeightedEhrhartPolynomial[assoc, "ScaleSymbol" -> scale]
];

EvaluateParametricCount[result_Association, values_List] := Module[
    {params, polynomial},
    If[! KeyExistsQ[result, "Polynomial"], Message[WeightedEhrhartPolynomial::assoc]; Return[$Failed]];
    params = result["ParameterSymbols"];
    If[Length[params] =!= Length[values], Message[EvaluateParametricCount::params, Length[params]]; Return[$Failed]];
    polynomial = result["Polynomial"];
    polynomial /. Thread[params -> values]
];

ToddOperator[expr_, vars_List] := Fold[toddUnivariate, expr, vars];

WeightedHStarPolynomial[assoc_Association, opts : OptionsPattern[]] := Module[
    {
        ehrhartAssoc, paramAssoc, dim, weightDeg, totalDeg, tVar, coeffs, z, gf,
        numerator
    },
    ehrhartAssoc = If[KeyExistsQ[assoc, "ScaleSymbol"], assoc, WeightedEhrhartPolynomial[assoc]];
    If[ehrhartAssoc === $Failed, Return[$Failed]];
    paramAssoc = Lookup[ehrhartAssoc, "ParametricResult", assoc];
    dim = Lookup[paramAssoc, "Dimension", Missing["KeyAbsent", "Dimension"]];
    weightDeg = Lookup[paramAssoc, "WeightDegree", Missing["KeyAbsent", "WeightDegree"]];
    If[ ! (IntegerQ[dim] && IntegerQ[weightDeg]),
        Message[WeightedHStarPolynomial::dim]; Return[$Failed]
    ];
    totalDeg = dim + weightDeg;
    z = OptionValue["SeriesVariable"];
    tVar = Lookup[ehrhartAssoc, "ScaleSymbol", Symbol["t"]];
    coeffs = CoefficientList[Expand[ehrhartAssoc["Polynomial"]], tVar];
    gf = Sum[
        coeffs[[k + 1]]*eulerianPolynomial[k, z]/(1 - z)^(k + 1),
        {k, 0, Length[coeffs] - 1}
    ];
    numerator = Expand@Normal@Series[(1 - z)^(totalDeg + 1)*gf, {z, 0, totalDeg}];
    <|
        "Polynomial" -> numerator,
        "SeriesVariable" -> z,
        "TotalDegree" -> totalDeg,
        "Ehrhart" -> ehrhartAssoc,
        "ParametricResult" -> paramAssoc
    |>
];

WeightedHStarPolynomial[A_List?MatrixQ, b0_List, weight_, opts : OptionsPattern[]] := Module[
    {ehrhart},
    ehrhart = WeightedEhrhartPolynomial[A, b0, weight];
    If[ehrhart === $Failed, Return[$Failed]];
    WeightedHStarPolynomial[ehrhart, opts]
];

ParametricWeightedIntegerPointCountAlgorithm[A_List?MatrixQ, b0_List, weight_, opts : OptionsPattern[]] := Module[
    {result, filters, triangulationStep, integrationStep, toddStep},
    filters = FilterRules[{opts}, Options[ParametricWeightedIntegerPointCount]];
    result = ParametricWeightedIntegerPointCount[A, b0, weight, Sequence @@ filters];
    If[result === $Failed, Message[ParametricWeightedIntegerPointCountAlgorithm::assoc]; Return[$Failed]];
    triangulationStep = <|
        "Description" -> "Step 1: triangulate the smooth polytope P_A(b^0).",
        "Vertices" -> result["Vertices"],
        "Simplices" -> result["Simplices"]
    |>;
    integrationStep = <|
        "Description" -> "Step 2: integrate the weight over P_A(b+h) via the simplex formula.",
        "IntegralPolynomial" -> result["IntegralBeforeTodd"]
    |>;
    toddStep = <|
        "Description" -> "Step 3: apply the multivariate Todd operator and set h=0.",
        "Polynomial" -> result["Polynomial"]
    |>;
    <|
        "TriangulationStep" -> triangulationStep,
        "IntegrationStep" -> integrationStep,
        "ToddStep" -> toddStep,
        "Result" -> result
    |>
];

WeightedHStarDilateAnalysis[assoc_, baseValues_List, dilates_List, opts : OptionsPattern[]] := Module[
    {hstar, paramAssoc, params, z, wp, tol, baseVec, results},
    hstar = If[KeyExistsQ[assoc, "SeriesVariable"] && KeyExistsQ[assoc, "ParametricResult"],
        assoc,
        WeightedHStarPolynomial[assoc]
    ];
    If[hstar === $Failed, Return[$Failed]];
    paramAssoc = hstar["ParametricResult"];
    params = Lookup[paramAssoc, "ParameterSymbols", Missing["KeyAbsent", "ParameterSymbols"]];
    If[! ListQ[params] || Length[params] =!= Length[baseValues],
        Message[WeightedHStarDilateAnalysis::params, Length[params]]; Return[$Failed]
    ];
    baseVec = baseValues;
    z = hstar["SeriesVariable"];
    wp = OptionValue["WorkingPrecision"];
    tol = OptionValue["RootTolerance"];
    results = Table[
        With[{rules = Thread[params -> r*baseVec]},
            Module[{poly = Expand[hstar["Polynomial"] /. rules], coeffs, signPattern,
                    nonZeroSigns, sameSignQ, rootPairs, rootVals, allRealQ, negRealQ},
                coeffs = CoefficientList[poly, z];
                signPattern = Sign[coeffs];
                nonZeroSigns = DeleteCases[signPattern, 0];
                sameSignQ = (nonZeroSigns === {} || Length[DeleteDuplicates[nonZeroSigns]] == 1);
                rootPairs = Quiet[NSolve[poly == 0, z, WorkingPrecision -> wp]];
                rootVals = z /. rootPairs;
                allRealQ = AllTrue[rootVals, Abs[Im[#]] <= tol &];
                negRealQ = allRealQ && AllTrue[rootVals, Re[#] < -tol &];
                <|
                    "Scale" -> r,
                    "Polynomial" -> poly,
                    "Coefficients" -> coeffs,
                    "SignPattern" -> signPattern,
                    "SameSignQ" -> sameSignQ,
                    "Roots" -> rootVals,
                    "AllRealRootsQ" -> allRealQ,
                    "AllNegativeRealRootsQ" -> negRealQ
                |>
            ]
        ],
        {r, dilates}
    ];
    <|
        "Results" -> results,
        "SeriesVariable" -> z,
        "ParametricResult" -> paramAssoc,
        "BaseValues" -> baseVec,
        "WorkingPrecision" -> wp,
        "RootTolerance" -> tol
    |>
];

WeightedHStarPositivityRegion[assoc_, baseValues_List, weightParams_List] := Module[
    {hstar, paramAssoc, params, z, baseSub, coeffs, inequalities, reduced},
    hstar = If[KeyExistsQ[assoc, "SeriesVariable"] && KeyExistsQ[assoc, "ParametricResult"],
        assoc,
        WeightedHStarPolynomial[assoc]
    ];
    If[hstar === $Failed, Return[$Failed]];
    paramAssoc = hstar["ParametricResult"];
    params = Lookup[paramAssoc, "ParameterSymbols", Missing["KeyAbsent", "ParameterSymbols"]];
    If[! ListQ[params] || Length[params] =!= Length[baseValues],
        Message[WeightedHStarPositivityRegion::params, Length[params]]; Return[$Failed]
    ];
    z = hstar["SeriesVariable"];
    baseSub = Expand[hstar["Polynomial"] /. Thread[params -> baseValues]];
    coeffs = CoefficientList[baseSub, z];
    inequalities = Thread[coeffs >= 0];
    reduced = Quiet[Reduce[inequalities, weightParams, Reals]];
    <|
        "CoefficientPolynomials" -> coeffs,
        "Inequalities" -> inequalities,
        "ReducedRegion" -> reduced,
        "SeriesVariable" -> z,
        "WeightParameters" -> weightParams,
        "BaseValues" -> baseValues,
        "ParametricResult" -> paramAssoc
    |>
];

WeightedHStarImageSpace[assoc_, baseValues_List, weightParams_List] := Module[
    {hstar, paramAssoc, params, z, baseSub, coeffs, matrix, rank, basisPolynomials},
    hstar = If[KeyExistsQ[assoc, "SeriesVariable"] && KeyExistsQ[assoc, "ParametricResult"],
        assoc,
        WeightedHStarPolynomial[assoc]
    ];
    If[hstar === $Failed, Return[$Failed]];
    paramAssoc = hstar["ParametricResult"];
    params = Lookup[paramAssoc, "ParameterSymbols", Missing["KeyAbsent", "ParameterSymbols"]];
    If[! ListQ[params] || Length[params] =!= Length[baseValues],
        Message[WeightedHStarImageSpace::params, Length[params]]; Return[$Failed]
    ];
    z = hstar["SeriesVariable"];
    baseSub = Expand[hstar["Polynomial"] /. Thread[params -> baseValues]];
    coeffs = CoefficientList[baseSub, z];
    matrix = Table[Coefficient[coeffs[[i]], weightParams[[j]]], {i, Length[coeffs]}, {j, Length[weightParams]}];
    rank = MatrixRank[matrix];
    basisPolynomials = Table[
        Expand[baseSub /. Thread[weightParams -> UnitVector[Length[weightParams], j]]],
        {j, Length[weightParams]}
    ];
    <|
        "CoefficientMatrix" -> matrix,
        "ImageDimension" -> rank,
        "BasisFromMonomials" -> basisPolynomials,
        "SeriesVariable" -> z,
        "CoefficientPolynomials" -> coeffs,
        "WeightParameters" -> weightParams,
        "BaseValues" -> baseValues,
        "ParametricResult" -> paramAssoc
    |>
];

WeightedHStarSignPatterns[assoc_, baseValues_List, weightParams_List, samples_List] := Module[
    {hstar, paramAssoc, params, z, baseSub, results},
    hstar = If[KeyExistsQ[assoc, "SeriesVariable"] && KeyExistsQ[assoc, "ParametricResult"],
        assoc,
        WeightedHStarPolynomial[assoc]
    ];
    If[hstar === $Failed, Return[$Failed]];
    paramAssoc = hstar["ParametricResult"];
    params = Lookup[paramAssoc, "ParameterSymbols", Missing["KeyAbsent", "ParameterSymbols"]];
    If[! ListQ[params] || Length[params] =!= Length[baseValues],
        Message[WeightedHStarSignPatterns::params, Length[params]]; Return[$Failed]
    ];
    z = hstar["SeriesVariable"];
    baseSub = Expand[hstar["Polynomial"] /. Thread[params -> baseValues]];
    results = Table[
        Module[{pattern, coeffVec},
            coeffVec = CoefficientList[Expand[baseSub /. Thread[weightParams -> sample]], z];
            pattern = Sign[coeffVec];
            <|"Parameters" -> sample, "Coefficients" -> coeffVec, "SignPattern" -> pattern|>
        ],
        {sample, samples}
    ];
    <|
        "Samples" -> results,
        "SeriesVariable" -> z,
        "WeightParameters" -> weightParams,
        "BaseValues" -> baseValues,
        "ParametricResult" -> paramAssoc
    |>
];

(* Helper implementations *)

resolveSymbolList[list_, n_, prefix_] := Module[{symbols},
    Which[
        list === Automatic,
            symbols = Table[Symbol[prefix <> ToString[k]], {k, 1, n}],
        ListQ[list] && Length[list] == n,
            symbols = list,
        True,
            Message[ParametricWeightedIntegerPointCount::dim]; Return[$Failed]
    ];
    symbols
];

normalizeWeight[weight_, varsOpt_, d_] := Module[
    {vars, weightFunction, probeVars, expr, monomials, degrees},
    vars = varsOpt;
    Which[
        Head[weight] === Function,
            weightFunction = weight,
        vars =!= Automatic && ListQ[vars] && Length[vars] == d,
            weightFunction = Function[Evaluate[vars], Evaluate[weight]],
        True,
            Message[ParametricWeightedIntegerPointCount::weight]; Return[$Failed]
    ];
    probeVars = Array[Unique["x"], d];
    expr = Expand[weightFunction @@ probeVars];
    If[! PolynomialQ[expr, probeVars], Message[ParametricWeightedIntegerPointCount::weight]; Return[$Failed]];
    monomials = DeleteCases[MonomialList[expr, probeVars], 0];
    degrees = Total[Exponent[#, probeVars]] & /@ monomials;
    If[degrees === {}, degrees = {0}];
    If[Length[DeleteDuplicates[degrees]] > 1,
        Message[ParametricWeightedIntegerPointCount::inhom, DeleteDuplicates[degrees]]; Return[$Failed]
    ];
    {expr, probeVars, First[degrees]}
];

enumerateVertices[A_, b0_, d_] := Module[
    {n = Length[b0], combos, vertices = {}, facets = {}, Ai, xi, inequalities, ordering},
    combos = Subsets[Range[n], {d}];
    Do[
        Ai = A[[combo]];
        If[Det[Ai] == 0, Continue[]];
        xi = LinearSolve[Ai, b0[[combo]]];
        inequalities = A.xi - b0;
        If[Max[inequalities] <= 0 && 
            ! MemberQ[vertices, xi],
            AppendTo[vertices, xi];
            AppendTo[facets, combo]
        ],
        {combo, combos}
    ];
    If[vertices === {}, Return[$Failed]];
    ordering = Ordering[vertices];
    {vertices[[ordering]], facets[[ordering]]}
];

buildSymbolicVertices[A_, vertexFacets_, bSymbols_, hSymbols_] := Module[
    {bh = bSymbols + hSymbols},
    LinearSolve[A[[#]], bh[[#]]] & /@ vertexFacets
];

triangulateWithDelaunay[points_, d_, workingPrec_, jitter_] := Module[
    {pts, noise, mesh, cells, extract},
    pts = N[points, workingPrec];
    BlockRandom[
        SeedRandom[12345];
        noise = RandomReal[{-jitter, jitter}, {Length[pts], d}];
    ];
    mesh = Quiet[DelaunayMesh[pts + noise]];
    cells = MeshCells[mesh, d];
    extract[cell_] := Module[{head = Head[cell], data = List @@ cell},
        Which[
            head === Polygon || head === Triangle || head === Tetrahedron || head === Simplex,
                First[data],
            head === Cell,
                Last[data],
            True,
                $Failed
        ]
    ];
    Replace[extract /@ cells, $Failed -> Sequence[], {1}]
];

buildSimplexData[simplices_, vertexCoords_] := Module[
    {orientation, matrix, base, diffs},
    Table[
        base = vertexCoords[[simplex[[1]]]];
        diffs = (vertexCoords[[#]] - base) & /@ Rest[simplex];
        matrix = Transpose[diffs];
        orientation = Sign[Det[matrix]];
        <|"Vertices" -> simplex, "Orientation" -> orientation|>,
        {simplex, simplices}
    ]
];

buildVertexAssociations[coords_, facets_, symbolic_] := Table[
    <|
        "Index" -> i,
        "Coordinates" -> coords[[i]],
        "Facets" -> facets[[i]],
        "SymbolicCoordinates" -> symbolic[[i]]
    |>,
    {i, Length[coords]}
];

SimplexIntegralPolynomial[vertices_, orientation_, weightExpr_, weightVars_, m_] := Module[
    {d, detSymbolic, volume, combos, zeroVec, sumTerm, diffs},
    d = Length[First[vertices]];
    diffs = Map[# - vertices[[1]] &, Rest[vertices]];
    detSymbolic = Det[Transpose[diffs]];
    volume = orientation*detSymbolic/Factorial[d];
    combos = multiIndexTuples[d + 1, m];
    zeroVec = ConstantArray[0, d];
    sumTerm = Sum[
        With[{indices = combo},
            Sum[
                With[
                    {
                        point = If[m == 0, zeroVec, Sum[eps[[k]]*vertices[[indices[[k]]]], {k, m}]],
                        epsProd = Times @@ eps
                    },
                    epsProd*(weightExpr /. Thread[weightVars -> point])
                ],
                {eps, Tuples[{-1, 1}, m]}
            ]
        ],
        {combo, combos}
    ];
    volume*sumTerm/(2^m*Factorial[m]*Binomial[m + d, m])
];

multiIndexTuples[_, 0] := {{}};
multiIndexTuples[_, 0, _] := {{}};
multiIndexTuples[n_, m_] := multiIndexTuples[n, m, 1];
multiIndexTuples[n_, m_, min_] := Module[{result = {}},
    If[min > n, Return[{}]];
    Do[
        result = Join[result, Prepend[#, i] & /@ multiIndexTuples[n, m - 1, i]],
        {i, min, n}
    ];
    result
];

toddUnivariate[expr_, var_] := Module[{deg = Exponent[expr, var]},
    If[deg === -Infinity, Return[expr]];
    Sum[(-1)^k*BernoulliB[k]/k!*D[expr, {var, k}], {k, 0, deg}]
];

eulerianNumber[0, 0] := 1;
eulerianNumber[0, _Integer?Positive] := 0;
eulerianNumber[n_Integer?Positive, m_Integer] /; (0 <= m < n) := Sum[
    (-1)^j*Binomial[n + 1, j]*(m + 1 - j)^n,
    {j, 0, m + 1}
];
eulerianNumber[_, _] := 0;

eulerianPolynomial[0, _] := 1;
eulerianPolynomial[k_Integer?Positive, z_] := Sum[eulerianNumber[k, j] z^(j + 1), {j, 0, k - 1}];

End[];
EndPackage[];
