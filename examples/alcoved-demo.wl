repoDir = FileNameJoin[{DirectoryName[$InputFileName], ".."}];
Get[FileNameJoin[{repoDir, "src", "WeightedEhrhart.wl"}]];

(* Sample smooth polytope: axis-aligned rectangle *)
A = {{1, 0}, {-1, 0}, {0, 1}, {0, -1}};
b0 = {2, 0, 3, 0};
weight = Function[{x1, x2}, x1*x2];

paramResult = ParametricWeightedIntegerPointCount[A, b0, weight,
   "ParameterSymbols" -> {bx, bx0, by, by0}];
Print["Parametric weighted count:", Simplify[paramResult["Polynomial"]]];

algorithmReport = ParametricWeightedIntegerPointCountAlgorithm[A, b0, weight,
   "ParameterSymbols" -> {bx, bx0, by, by0}];
Print["Algorithm 1 summary:"];
Print["  Triangulation simplices: ", algorithmReport["TriangulationStep"]["Simplices"]];
Print["  Integration polynomial: ", algorithmReport["IntegrationStep"]["IntegralPolynomial"]];
Print["  Todd step polynomial: ", algorithmReport["ToddStep"]["Polynomial"]];

vars = Array[x, 2];
perturbSymbols = paramResult["PerturbationSymbols"];
zeroPerturb = ConstantArray[0, Length[perturbSymbols]];
latticeSum[bVec_] := Module[{vertexCoords, bounds, ranges, inequalities, points},
   vertexCoords = (#["SymbolicCoordinates"] /. 
        Thread[paramResult["ParameterSymbols"] -> bVec] /. 
        Thread[perturbSymbols -> zeroPerturb]) & /@ 
     paramResult["Vertices"];
   bounds = Transpose[{Floor[Min /@ Transpose[vertexCoords]] - 1, 
       Ceiling[Max /@ Transpose[vertexCoords]] + 1}];
   ranges = Range @@@ bounds;
   inequalities = And @@ Thread[A.vars <= bVec];
   points = Select[Tuples[ranges], TrueQ[inequalities /. Thread[vars -> #]] &];
   Total[(weight @@ #) & /@ points]
   ];

sampleB = {2, 0, 3, 0};
paramValue = EvaluateParametricCount[paramResult, sampleB];
weightedSum = latticeSum[sampleB];
Print["Polynomial vs brute force:", {paramValue, weightedSum}];

ehrhart = WeightedEhrhartPolynomial[paramResult];
Print["Weighted Ehrhart polynomial:", ehrhart["Polynomial"]];

testT = 3;
scaledB = testT*sampleB;
scaledEval = EvaluateParametricCount[paramResult, scaledB];
scaledSum = latticeSum[scaledB];
Print["Ehrhart(t) vs brute force at t=", testT, ":", {ehrhart["Polynomial"] /. ehrhart["ScaleSymbol"] -> testT /. Thread[paramResult["ParameterSymbols"] -> sampleB], scaledSum}];

hstar = WeightedHStarPolynomial[ehrhart];
z = hstar["SeriesVariable"];
Print["Weighted h^*-polynomial:", hstar["Polynomial"]];

(* Verify Ehrhart polynomial reconstruction from h^* coefficients *)
hCoeffs = CoefficientList[hstar["Polynomial"], z];
totalDeg = hstar["TotalDegree"];
tVar = ehrhart["ScaleSymbol"];
params = paramResult["ParameterSymbols"];
reconstruct[tt_, paramVec_] := Sum[
    hCoeffs[[i + 1]]*Binomial[tt + totalDeg - i, totalDeg],
    {i, 0, totalDeg}
] /. Thread[params -> paramVec];

checkVals = Table[
    With[{tVal = k},
        {
            tVal,
            (ehrhart["Polynomial"] /. tVar -> tVal /. Thread[params -> sampleB]),
            reconstruct[tVal, sampleB]
        }
    ],
    {k, 0, totalDeg}
];
Print["h^* reconstruction check (t, Ehrhart(t), reconstructed):", checkVals];

(* Analyze dilates and their h^* behaviour *)
dilateAnalysis = WeightedHStarDilateAnalysis[paramResult, sampleB, {1, 2, 5}];
analysisRows = dilateAnalysis["Results"] /. rAssoc_Association :> {
     rAssoc["Scale"],
     rAssoc["SameSignQ"],
     rAssoc["AllRealRootsQ"],
     rAssoc["AllNegativeRealRootsQ"]
};
Print["Dilate summary (r, same-sign?, all-real?, all-negative-real?):", analysisRows];

(* Positivity region for a symbolic weight *)
Clear[a, b];
weightPos = Function[{x1, x2}, a*x1 + b*x2];
paramPos = ParametricWeightedIntegerPointCount[A, b0, weightPos,
   "ParameterSymbols" -> {bx, bx0, by, by0}];
hstarPos = WeightedHStarPolynomial[paramPos];
positivity = WeightedHStarPositivityRegion[hstarPos, sampleB, {a, b}];
Print["Weighted h^* coefficient inequalities (in terms of a, b):", positivity["Inequalities"]];
Print["Reduced cone for (a,b):", positivity["ReducedRegion"]];

imageData = WeightedHStarImageSpace[hstarPos, sampleB, {a, b}];
Print["Image dimension for L_{P,m}:", imageData["ImageDimension"]];
Print["Coefficient matrix mapping (a,b) to h^* coefficients:", imageData["CoefficientMatrix"]];

signSamples = {{1, 0}, {0, 1}, {1, -1}, {2, -1}};
signReport = WeightedHStarSignPatterns[hstarPos, sampleB, {a, b}, signSamples];
Print["Sign patterns for sample weights:"];
Do[
   Print["  params -> ", entry["Parameters"], ", pattern -> ", entry["SignPattern"]],
   {entry, signReport["Samples"]}
];
