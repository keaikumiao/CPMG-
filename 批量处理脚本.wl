(* ============================================================
   批量 CPMG 拟合脚本 - 需要处理的数据
   单指数: 乙醇, 重水 (纯体系)
   双指数: 其余混合体系
   基于 CPMGLowFitVr3(1).nb 逻辑
   2026-06-10
   ============================================================ *)

LaunchKernels[];

(* --- fPlot 拟合函数 --- *)
fPlot[data_, name_, color_, modelIndex_, Legendloca_] := Module[{
    model, llParameter, lParameter, parameters, point, fit, fuc, line, tau,
    pairs, sortedPairs, para, P, RSquared, Truncate, RsquaredRule
},
    Truncate[x_?NumericQ, n_Integer: 4] := Floor[x * 10^n] / 10^n;

    model = {
        f1 * Exp[-t / Subscript[\[Tau], 1]],
        i0 * (f1 * Exp[-t / Subscript[\[Tau], 1]] + (1 - f1) * Exp[-t / Subscript[\[Tau], 2]]),
        i0 * (f1 * Exp[-t / Subscript[\[Tau], 1]] + f2 * Exp[-t / Subscript[\[Tau], 2]] +
              (1 - f1 - f2) * Exp[-t / Subscript[\[Tau], 3]])
    };

    llParameter = {
        {f1, Subscript[\[Tau], 1]},
        {i0, Subscript[\[Tau], 1], Subscript[\[Tau], 2], f1},
        {i0, Subscript[\[Tau], 1], Subscript[\[Tau], 2], Subscript[\[Tau], 3], f1, f2}
    };

    lParameter = {
        {f1, Subscript[\[Tau], 1]},
        {i0, f1, Subscript[\[Tau], 1], 1 - f1, Subscript[\[Tau], 2]},
        {i0, f1, Subscript[\[Tau], 1], f2, Subscript[\[Tau], 2], 1 - f1 - f2, Subscript[\[Tau], 3]}
    };

    parameters = {
        {"f1", "\!\(\*SubscriptBox[\(T\), \(2\)]\)"},
        {"i0", "f1", "\!\(\*SubscriptBox[\(T\), \(2\)]\)_1", "f2", "\!\(\*SubscriptBox[\(T\), \(2\)]\)_2"},
        {"i0", "f1", "\!\(\*SubscriptBox[\(T\), \(2\)]\)_1", "f2", "\!\(\*SubscriptBox[\(T\), \(2\)]\)_2",
         "f3", "\!\(\*SubscriptBox[\(T\), \(2\)]\)_3"}
    };

    fit = FindFit[data, model[[modelIndex]], llParameter[[modelIndex]], t];
    fuc = model[[modelIndex]] /. fit;
    tau = lParameter[[modelIndex]] /. fit;

    Module[{yData, yFit, meanY, SSres, SStot},
        yData = data[[All, 2]];
        meanY = Mean[yData];
        yFit = (model[[modelIndex]] /. fit) /. {t -> data[[All, 1]]};
        SSres = Total[(yData - yFit)^2];
        SStot = Total[(yData - meanY)^2];
        RSquared = N[Truncate[1 - SSres / SStot, 4]];
        RsquaredRule = "\!\(\*SuperscriptBox[\(R\), \(2\)]\)" -> RSquared;
    ];

    point = ListLogPlot[data,
        PlotRange -> plotRange,
        Frame -> True,
        PlotMarkers -> {Graphics[{
            AbsoluteThickness[0.75],
            EdgeForm[color],
            FaceForm[Directive[Opacity[0.35], color]],
            Disk[{0, 0}]
        }], 0.035},
        FrameStyle -> Directive[Black, AbsoluteThickness[3]],
        FrameTicks -> {{True, None}, {True, None}},
        FrameTicksStyle -> Directive[Black, 32, FontFamily -> "Times New Roman",
            AbsoluteThickness[2], Bold],
        ImageSize -> 500,
        AspectRatio -> 4/5
    ];

    If[modelIndex == 1,
        line = LogPlot[fuc, {t, 0, 14},
            PlotStyle -> Directive[color, AbsoluteThickness[3]],
            PlotLegends -> Placed[
                LineLegend[{Style[name, Black, 22, AbsoluteThickness[3],
                    FontFamily -> "Times New Roman", Bold]},
                    LegendMarkerSize -> {25, 5}, LegendMargins -> 1.5],
                Legendloca]
        ];
        pairs = Partition[tau, 2];
        sortedPairs = SortBy[pairs, Last];
        para = Thread[parameters[[modelIndex]] -> Flatten[sortedPairs]];
    ,
        line = LogPlot[fuc, {t, 0, 14},
            PlotStyle -> Directive[color, AbsoluteThickness[3], Dashed],
            PlotLegends -> Placed[
                LineLegend[{Style[name, Black, 22, AbsoluteThickness[3],
                    FontFamily -> "Times New Roman", Bold]},
                    LegendMarkerSize -> {25, 5}, LegendMargins -> 1.5],
                Legendloca]
        ];
        pairs = Partition[Rest[tau], 2];
        sortedPairs = SortBy[pairs, Last];
        para = Thread[parameters[[modelIndex]] -> Join[{tau[[1]]}, Flatten[sortedPairs]]];
    ];

    para = Append[para, RsquaredRule];
    P = Show[point, line];
    {para, sortedPairs, P, RSquared}
];

(* --- 颜色 --- *)
color = {
    RGBColor["#4E74B4"],
    RGBColor["#96D1E0"],
    RGBColor["#FDBCA7"],
    RGBColor["#E12E40"]
};

(* --- 样品定义: {组名, 目录名, 模型(1=单指数/2=双指数)} --- *)
baseDataDir = "/Users/keaikumiao/Desktop/乙醇水/原始数据/NMR数据/需要处理的数据";
baseOutputDir = "/Users/keaikumiao/Desktop/乙醇水/质子拆分/原始数据/claude处理数据";

sampleGroups = {
    (* 纯体系 - 单指数 *)
    {"纯乙醇", "乙醇", 1},
    {"纯重水", "重水", 1},

    (* 乙醇-重水混合 - 双指数 *)
    {"乙醇1重水9", "乙醇1重水9", 2},
    {"乙醇2重水8", "乙醇2重水8", 2},
    {"乙醇3重水7", "乙醇3重水7", 2},
    {"乙醇4重水6", "乙醇4重水6", 2},
    {"乙醇5重水5", "乙醇5重水5", 2},
    {"乙醇6重水4", "乙醇6重水4", 2},
    {"乙醇7重水3", "乙醇7重水3", 2},
    {"乙醇8重水2", "乙醇8重水2", 2},
    {"乙醇9重水1", "乙醇9重水1", 2},

    (* 乙醇-水混合 - 双指数 *)
    {"乙醇5水5",  "乙醇5水5",  2},
    {"乙醇6水4",  "乙醇6水4",  2},
    {"乙醇7水3",  "乙醇7水3",  2},
    {"乙醇8水2",  "乙醇8水2",  2},
    {"乙醇9水1",  "乙醇9水1",  2}
};

(* --- 逐组处理 --- *)
Do[
    groupName = sampleGroups[[g, 1]];
    subDir    = sampleGroups[[g, 2]];
    modelIdx  = sampleGroups[[g, 3]];
    groupDir  = FileNameJoin[{baseDataDir, subDir}];

    modelLabel = If[modelIdx == 1, "单指数", "双指数"];

    Print[""];
    Print[">>>>>> 处理: ", groupName, " (", modelLabel, ") <<<<<<"];
    Print["数据目录: ", groupDir];

    SetDirectory[groupDir];

    targetFiles = FileNames["*.Invfit", groupDir, Infinity];
    Print["找到 ", Length[targetFiles], " 个 Invfit 文件"];

    rawdata = Import[#, "Table"] & /@ targetFiles;

    (* 提取温度 - 包括 "21.3°C" 等格式 *)
    names = Flatten[StringCases[
        FileBaseName /@ targetFiles,
        RegularExpression["(\\d+(?:\\.\\d+)?\\s*(?:°C|℃))"] -> "$1"
    ]];
    Print["温度: ", names];

    time = rawdata[[All, All, 1]] / 1000;
    t2 = rawdata[[All, All, 2]] / rawdata[[All, 1, 2]];
    lldata = MapThread[Transpose[{#1, #2}] &, {time, t2}];
    ldata = N[#] & /@ lldata;

    datas = Map[Select[#, (0 < #[[2]] < 1) &] &, ldata];

    data = datas[[;;4]];
    colors = color[[;;4]];
    name = names[[;;4]];

    mIdxList = ConstantArray[modelIdx, Length[data]];

    plotRange = {{0, 14}, {0.0002, 2.0}};

    Print["开始 ", modelLabel, " 拟合..."];
    fplot = ParallelMap[
        fPlot[#[[1]], #[[2]], #[[3]], #[[4]], Right] &,
        Transpose[{data, name, colors, mIdxList}]
    ];

    llSortedParas = Flatten[#] & /@ fplot[[All, 2]];
    llRsq = fplot[[All, 4]];

    Print["====== ", groupName, " 拟合结果 ======"];
    Do[
        Print["  >> ", name[[i]], ": ", fplot[[i, 1]]];
    , {i, 1, Length[name]}];

    (* 汇总 *)
    If[modelIdx == 1,
        summaryTable = Table[
            {name[[i]], N[Round[llSortedParas[[i, 1]], 0.0001]],
             N[Round[llSortedParas[[i, 2]], 0.0001]], llRsq[[i]]},
            {i, 1, Length[name]}
        ];
        Print[TableForm[summaryTable,
            TableHeadings -> {None, {"温度", "f1", "T2 (s)", "R²"}}]];
    ,
        summaryTable = Table[
            {name[[i]], N[Round[llSortedParas[[i, 1]], 0.0001]],
             N[Round[llSortedParas[[i, 2]], 0.0001]],
             N[Round[llSortedParas[[i, 3]], 0.0001]],
             N[Round[llSortedParas[[i, 4]], 0.0001]], llRsq[[i]]},
            {i, 1, Length[name]}
        ];
        Print[TableForm[summaryTable,
            TableHeadings -> {None, {"温度", "f1", "T2_1 (s)", "f2", "T2_2 (s)", "R²"}}]];
    ];

    (* 组合图 *)
    llPlots = Show[
        fplot[[All, 3]],
        FrameLabel -> {
            Style["Time (s)", 34, FontFamily -> "Times New Roman", Bold],
            Style["Relative Echo Intensity (a.u.)", 34, FontFamily -> "Times New Roman", Bold]
        }
    ];

    (* 导出 *)
    outputDir = FileNameJoin[{baseOutputDir, groupName <> "_" <> modelLabel <> "拟合_20260610"}];
    Quiet[CreateDirectory[outputDir]];
    SetDirectory[outputDir];
    Print["输出: ", outputDir];

    colHeaders = Join[
        {"f1", "T2_1", "f2", "T2_2", "f3", "T2_3"}[[;; Max[Length /@ llSortedParas]]],
        {"R^2"}
    ];
    llDataForExport = MapThread[Append, {llSortedParas, llRsq}];
    dataWithRowNames = MapThread[Prepend, {llDataForExport, name}];
    finalData = Prepend[dataWithRowNames, Prepend[colHeaders, ""]];
    Export[groupName <> "_" <> modelLabel <> "拟合.xlsx", finalData];
    Export[groupName <> "_" <> modelLabel <> "拟合.png", llPlots, ImageResolution -> 600];

    Do[
        Export[name[[i]] <> "_拟合数据.txt",
            Prepend[data[[i]], {"Time(s)", "NormalizedSignal"}], "Table"];
    , {i, 1, Length[name]}];

    Print[">>>>>> ", groupName, " 完成! <<<<<<"];

, {g, 1, Length[sampleGroups]}];

Print[""];
Print["============================================"];
Print["  全部 ", Length[sampleGroups], " 组样品处理完成!"];
Print["  单指数: 2 组 (乙醇, 重水)"];
Print["  双指数: 14 组 (混合体系)"];
Print["============================================"];
