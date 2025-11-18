repoDir = FileNameJoin[{DirectoryName[$InputFileName], ".."}];
Get[FileNameJoin[{repoDir, "src", "WeightedEhrhart.wl"}]];

(* Sample smooth polytope: axis-aligned rectangle *)
A = {{1, 0}, {-1, 0}, {0, 1}, {0, -1}};
b0 = {2, 0, 3, 0};
weight = Function[{x1, x2}, x1*x2];

paramResult = ParametricWeightedIntegerPointCount[A, b0, weight,
   "ParameterSymbols" -> {bx, bx0, by, by0}];
Print["Parametric weighted count:", Simplify[paramResult["Polynomial"]]];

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
