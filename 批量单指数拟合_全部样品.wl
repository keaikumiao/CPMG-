(* ============================================================
   Batch CPMG Single-Exponential Fitting — 21 samples
   Outputs all files with ASCII names to avoid encoding issues.
   Chinese names applied by post-processing Python script.
   modelIndex = 1 (single exp: f1 * Exp[-t / T2])
   ============================================================ *)

Print["Batch CPMG Single-Exp Fitting — 21 samples"];
Print["============================================"];
LaunchKernels[];

(* --- fPlot function --- *)
fPlot[data_, name_, color_, modelIndex_, Legendloca_, plotRange_] := Module[{
    model, llParameter, lParameter, parameters, point, fit, fuc, line, tau,
    pairs, sortedPairs, para, P, RSquared, Truncate, RsquaredRule
},
    Truncate[x_?NumericQ, n_Integer:4] := Floor[x * 10^n] / 10^n;
    model = {
        f1 * Exp[-t / Subscript[\[Tau], 1]],
        i0*(f1*Exp[-t/Subscript[\[Tau],1]]+(1-f1)*Exp[-t/Subscript[\[Tau],2]]),
        i0*(f1*Exp[-t/Subscript[\[Tau],1]]+f2*Exp[-t/Subscript[\[Tau],2]]+
            (1-f1-f2)*Exp[-t/Subscript[\[Tau],3]])
    };
    llParameter = {
        {f1, Subscript[\[Tau], 1]},
        {i0, Subscript[\[Tau], 1], Subscript[\[Tau], 2], f1},
        {i0, Subscript[\[Tau], 1], Subscript[\[Tau], 2], Subscript[\[Tau], 3], f1, f2}
    };
    lParameter = {
        {f1, Subscript[\[Tau], 1]},
        {i0, f1, Subscript[\[Tau], 1], 1-f1, Subscript[\[Tau], 2]},
        {i0, f1, Subscript[\[Tau], 1], f2, Subscript[\[Tau], 2], 1-f1-f2, Subscript[\[Tau], 3]}
    };
    parameters = {
        {"f1", "\!\(\*SubscriptBox[\(T\), \(2\)]\)"},
        {"i0","f1","\!\(\*SubscriptBox[\(T\), \(2\)]\)_1","f2","\!\(\*SubscriptBox[\(T\), \(2\)]\)_2"},
        {"i0","f1","\!\(\*SubscriptBox[\(T\), \(2\)]\)_1","f2","\!\(\*SubscriptBox[\(T\), \(2\)]\)_2","f3","\!\(\*SubscriptBox[\(T\), \(2\)]\)_3"}
    };

    fit = FindFit[data, model[[modelIndex]], llParameter[[modelIndex]], t];
    fuc = model[[modelIndex]] /. fit;
    tau = lParameter[[modelIndex]] /. fit;

    Module[{yData, yFit, meanY, SSres, SStot},
        yData = data[[All, 2]]; meanY = Mean[yData];
        yFit = (model[[modelIndex]] /. fit) /. {t -> data[[All, 1]]};
        SSres = Total[(yData - yFit)^2]; SStot = Total[(yData - meanY)^2];
        RSquared = N[Truncate[1 - SSres / SStot, 4]];
        RsquaredRule = "\!\(\*SuperscriptBox[\(R\), \(2\)]\)" -> RSquared;
    ];

    point = ListLogPlot[data, PlotRange->plotRange, Frame->True,
        PlotMarkers->{Graphics[{AbsoluteThickness[0.75], EdgeForm[color],
            FaceForm[Directive[Opacity[0.35], color]], Disk[{0,0}]}], 0.035},
        FrameStyle->Directive[Black, AbsoluteThickness[3]],
        FrameTicks->{{True,None},{True,None}},
        FrameTicksStyle->Directive[Black,28,FontFamily->"Times New Roman",
            AbsoluteThickness[2],Bold],
        ImageSize->500, AspectRatio->4/5];

    line = LogPlot[fuc, {t,0,14},
        PlotStyle->Directive[color, AbsoluteThickness[3]],
        PlotLegends->Placed[LineLegend[
            {Style[name,Black,18,AbsoluteThickness[3],
                FontFamily->"Times New Roman",Bold]},
            LegendMarkerSize->{25,5},LegendMargins->1.5], Legendloca]];

    pairs = Partition[tau, 2];
    sortedPairs = SortBy[pairs, Last];
    para = Thread[parameters[[modelIndex]] -> Flatten[sortedPairs]];
    para = Append[para, RsquaredRule];
    P = Show[point, line];
    {para, sortedPairs, P, RSquared}
];

(* --- Colors --- *)
color = {
    RGBColor["#4E74B4"], RGBColor["#96D1E0"],
    RGBColor["#FDBCA7"], RGBColor["#E12E40"]
};

(* --- Extract temperature from file path --- *)
extractTemp[filePath_] := Module[{parts, parentDir, temp, baseName},
    parts = FileNameSplit[filePath];
    parentDir = parts[[-2]];
    temp = StringCases[parentDir, RegularExpression["(\\d+)\\s*°C"] -> "$1°C"];
    If[Length[temp] > 0, First[temp],
        baseName = parts[[-1]];
        temp = StringCases[baseName,
            RegularExpression["(\\d+(?:\\.\\d+)?)[°℃]"] -> "$1°C"];
        If[Length[temp] > 0, First[temp],
            temp = StringCases[baseName,
                RegularExpression["-(\\d+(?:\\.\\d+)?)"] -> "$1°C"];
            If[Length[temp] > 0, First[temp], parentDir]
        ]
    ]
];

(* --- Process single sample --- *)
processOneSample[dirName_, asciiName_, outputRoot_] := Module[{
    sampleDir, targetFiles, rawdata, names, time, t2, lldata, ldata, datas,
    data, name, colors, mi, plotRange, fplot, out, llSortedParas, llRsq,
    f1Val, tauVal, fucTmp, expData, tempName, maxTime, fitAtExp, oData,
    smoothTime, smoothFit, sData, llPlots, individualPlot
},
    sampleDir = "/tmp/ethanol_data/" <> dirName;
    Print[">> ", asciiName];
    targetFiles = FileNames["*.Invfit", sampleDir, Infinity];
    If[Length[targetFiles] == 0, Print["  SKIP: no files"]; Return[]];

    rawdata = Import[#, "Table"] & /@ targetFiles;
    names = extractTemp /@ targetFiles;
    Print["  Files: ", Length[targetFiles], "  Temps: ", names];

    time = rawdata[[All, All, 1]] / 1000;
    t2 = rawdata[[All, All, 2]] / rawdata[[All, 1, 2]];
    lldata = MapThread[Transpose[{#1, #2}] &, {time, t2}];
    ldata = N[#] & /@ lldata;
    datas = Map[Select[#, (0 < #[[2]] < 1) &] &, ldata];

    nTake = Min[4, Length[datas]];
    data = datas[[;; nTake]];
    colors = color[[;; nTake]];
    name = names[[;; nTake]];

    If[Length[data] == 0, Print["  SKIP: no valid data"]; Return[]];

    mi = ConstantArray[1, Length[data]];
    plotRange = {{0, 14}, {0.0002, 2.0}};

    fplot = Map[
        fPlot[#[[1]], #[[2]], #[[3]], #[[4]], Right, plotRange] &,
        Transpose[{data, name, colors, mi}]
    ];
    Print["  R2: ", fplot[[All, 4]]];

    llSortedParas = Flatten[#] & /@ fplot[[All, 2]];
    llRsq = fplot[[All, 4]];

    (* ALL output uses ASCII short names *)
    out = outputRoot <> "/" <> asciiName;
    Quiet[CreateDirectory[out]];

    (* Summary *)
    Do[Print["    ", name[[i]], ": f1=", N[Round[llSortedParas[[i,1]],0.0001]],
        " T2=", N[Round[llSortedParas[[i,2]],0.0001]], "s R2=", llRsq[[i]]];
    , {i, Length[name]}];
    Export[out <> "/" <> asciiName <> "_summary.xlsx",
        Prepend[MapThread[Prepend, {MapThread[Append, {llSortedParas,llRsq}],
        name}], Prepend[{"f1","T2(s)"},"Temp"]]];

    (* Per-temp exp+fit data *)
    Do[
        f1Val = llSortedParas[[i,1]]; tauVal = llSortedParas[[i,2]];
        fucTmp = f1Val * Exp[-t / tauVal];
        expData = data[[i]]; tempName = name[[i]];
        maxTime = Max[expData[[All,1]]];
        fitAtExp = Table[fucTmp /. t -> pt[[1]], {pt, expData}];
        oData = Table[{expData[[j,1]], expData[[j,2]], fitAtExp[[j]]},
            {j, Length[expData]}];
        Export[out <> "/" <> asciiName <> "_" <> tempName <> "_exp_fit.xlsx",
            Prepend[oData, {"Time(s)","Signal","FittedCurve"}],"XLSX"];
        smoothTime = Range[0, Ceiling[maxTime,1], Ceiling[maxTime,1]/199];
        smoothFit = Table[fucTmp /. t -> tt, {tt, smoothTime}];
        sData = Transpose[{smoothTime, smoothFit}];
        Export[out <> "/" <> asciiName <> "_" <> tempName <> "_curve.xlsx",
            Prepend[sData, {"Time(s)","FittedCurve"}],"XLSX"];
    , {i, Length[name]}];

    (* Combined plot *)
    llPlots = Show[fplot[[All,3]],
        FrameLabel->{Style["Time (s)",34,FontFamily->"Times New Roman",Bold],
            Style["Relative Echo Intensity (a.u.)",34,FontFamily->"Times New Roman",Bold]}];
    Export[out <> "/" <> asciiName <> "_combined.png", llPlots, ImageResolution->600];

    (* Individual temp plots *)
    Do[
        individualPlot = Show[fplot[[i,3]],
            FrameLabel->{Style["Time (s)",28,FontFamily->"Times New Roman",Bold],
                Style["Relative Echo Intensity (a.u.)",28,FontFamily->"Times New Roman",Bold]},
            ImageSize->500, AspectRatio->4/5];
        Export[out <> "/" <> asciiName <> "_" <> name[[i]] <> "_plot.png",
            individualPlot, ImageResolution->600];
    , {i, Length[name]}];
    Print["  DONE: ", asciiName];
];

(* ============================================================ *)
outputRoot = "/tmp/ethanol_output_ascii";
Quiet[CreateDirectory[outputRoot]];
Print["Output: ", outputRoot];

(* {文件夹名, ASCII短名} - 样本列表 *)
samples = {
    {"Water","Water"}, {"EtOH","EtOH"}, {"D2O","D2O"},
    {"E1W9","E1W9"}, {"E1D9","E1D9"}, {"E2W8","E2W8"}, {"E2D8","E2D8"},
    {"E3W7","E3W7"}, {"E3D7","E3D7"}, {"E4W6","E4W6"}, {"E4D6","E4D6"},
    {"E5W5","E5W5"}, {"E5D5","E5D5"}, {"E6W4","E6W4"}, {"E6D4","E6D4"},
    {"E7W3","E7W3"}, {"E7D3","E7D3"}, {"E8W2","E8W2"}, {"E8D2","E8D2"},
    {"E9W1","E9W1"}, {"E9D1","E9D1"}
};

Do[processOneSample[sp[[1]], sp[[2]], outputRoot], {sp, samples}];

(* --- Global summary --- *)
Print[""];
Print["Global summary..."];
all = {};
Do[
    targetFiles = FileNames["*.Invfit", "/tmp/ethanol_data/" <> sp[[1]], Infinity];
    If[Length[targetFiles] >= 1,
        rawdata = Import[#, "Table"] & /@ targetFiles;
        names = extractTemp /@ targetFiles;
        time = rawdata[[All, All, 1]] / 1000;
        t2 = rawdata[[All, All, 2]] / rawdata[[All, 1, 2]];
        lldata = MapThread[Transpose[{#1,#2}] &, {time, t2}];
        ldata = N[#] & /@ lldata;
        datas = Map[Select[#, (0 < #[[2]] < 1) &] &, ldata];
        nTake = Min[4, Length[datas]];
        data = datas[[;; nTake]];
        name = names[[;; nTake]];
        c4 = color[[;; nTake]];
        mi = ConstantArray[1, nTake];
        fplot = Map[fPlot[#[[1]],#[[2]],#[[3]],#[[4]],Right,{{0,14},{0.0002,2.0}}]&,
            Transpose[{data,name,c4,mi}]];
        ps = Flatten[#]& /@ fplot[[All,2]];
        rs = fplot[[All,4]];
        Do[AppendTo[all,{sp[[2]],name[[i]],
            N[Round[ps[[i,1]],0.0001]],N[Round[ps[[i,2]],0.0001]],rs[[i]]}],
        {i,Length[name]}];
    ];
, {sp, samples}];
Export[outputRoot <> "/global_summary.xlsx",
    Prepend[all,{"Sample","Temp","f1","T2(s)","R2"}]];
Print["Global: ", outputRoot, "/global_summary.xlsx"];
Print["DONE - 21 samples."];
