(* ============================================================
   乙醇/水混合物 CPMG 双指数拟合脚本
   基于 CPMGLowFitVr3(1).nb 的 Vr.2 逻辑
   处理: 乙醇1水9, 乙醇2水8, 乙醇3水7, 乙醇4水6
   modelIndex = 2 (双指数)
   2026-06-10
   ============================================================ *)

LaunchKernels[];

(* --- 定义 fPlot 拟合函数 (完全复现笔记本逻辑) --- *)
fPlot[data_, name_, color_, modelIndex_, Legendloca_] := Module[{
    model, llParameter, lParameter, parameters, point, fit, fuc, line, tau,
    pairs, sortedPairs, para, P, RSquared, Truncate, RsquaredRule
},
    Truncate[x_?NumericQ, n_Integer: 4] := Floor[x * 10^n] / 10^n;

    model = {
        f1 * Exp[-t / Subscript[\[Tau], 1]],                                              (* 1: 单指数 *)
        i0 * (f1 * Exp[-t / Subscript[\[Tau], 1]] + (1 - f1) * Exp[-t / Subscript[\[Tau], 2]]),  (* 2: 双指数 *)
        i0 * (f1 * Exp[-t / Subscript[\[Tau], 1]] + f2 * Exp[-t / Subscript[\[Tau], 2]] +
              (1 - f1 - f2) * Exp[-t / Subscript[\[Tau], 3]])                              (* 3: 三指数 *)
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

(* --- 颜色定义 --- *)
color = {
    RGBColor["#4E74B4"],  (* 22℃ *)
    RGBColor["#96D1E0"],  (* 30℃ *)
    RGBColor["#FDBCA7"],  (* 40℃ *)
    RGBColor["#E12E40"]   (* 50℃ *)
};

(* --- 要处理的样品组 --- *)
sampleGroups = {
    {"乙醇1水9", "/Users/keaikumiao/Desktop/乙醇水/原始数据/NMR数据/乙醇1水9"},
    {"乙醇2水8", "/Users/keaikumiao/Desktop/乙醇水/原始数据/NMR数据/乙醇2水8"},
    {"乙醇3水7", "/Users/keaikumiao/Desktop/乙醇水/原始数据/NMR数据/乙醇3水7"},
    {"乙醇4水6", "/Users/keaikumiao/Desktop/乙醇水/原始数据/NMR数据/乙醇4水6"}
};

baseOutputDir = "/Users/keaikumiao/Desktop/乙醇水/质子拆分/原始数据/claude处理数据";

(* --- 逐组处理 --- *)
Do[
    groupName = sampleGroups[[g, 1]];
    groupDir  = sampleGroups[[g, 2]];
    Print[""];
    Print[">>>>>> 处理样品组: ", groupName, " <<<<<<"];
    Print["数据目录: ", groupDir];

    (* 设置工作目录 *)
    SetDirectory[groupDir];

    (* 递归查找 Invfit 文件 *)
    targetFiles = FileNames["*.Invfit", groupDir, Infinity];
    Print["找到 ", Length[targetFiles], " 个 Invfit 文件"];

    (* 读取数据 *)
    rawdata = Import[#, "Table"] & /@ targetFiles;

    (* 提取温度名称 *)
    names = Flatten[StringCases[
        FileBaseName /@ targetFiles,
        RegularExpression["(\\d+\\s*(?:°C|℃))"] -> "$1"
    ]];
    Print["温度: ", names];

    (* 时间转换和归一化 *)
    time = rawdata[[All, All, 1]] / 1000;
    t2 = rawdata[[All, All, 2]] / rawdata[[All, 1, 2]];
    lldata = MapThread[Transpose[{#1, #2}] &, {time, t2}];
    ldata = N[#] & /@ lldata;

    (* 筛选: 0 < 信号 < 1 *)
    datas = Map[Select[#, (0 < #[[2]] < 1) &] &, ldata];

    (* 取前4个数据集 (22/30/40/50℃) *)
    data = datas[[;;4]];
    colors = color[[;;4]];
    name = names[[;;4]];

    (* 双指数模型 *)
    modelIndex = ConstantArray[2, Length[data]];
    Print["模型: 双指数 (modelIndex = 2)"];

    (* 坐标轴范围: 乙醇/水衰减范围大, 对数坐标需覆盖 ~0.0003-1.0 *)
    plotRange = {{0, 14}, {0.0002, 2.0}};

    (* 执行拟合 *)
    Print["开始拟合..."];
    fplot = ParallelMap[
        fPlot[#[[1]], #[[2]], #[[3]], #[[4]], Right] &,
        Transpose[{data, name, colors, modelIndex}]
    ];

    llSortedParas = Flatten[#] & /@ fplot[[All, 2]];
    llRsq = fplot[[All, 4]];

    (* 打印拟合结果 *)
    Print["====== ", groupName, " 拟合结果 ======"];
    Do[
        Print[">> ", name[[i]], ":"];
        Print["   ", fplot[[i, 1]]];
    , {i, 1, Length[name]}];

    (* 汇总表 *)
    summaryTable = Table[
        {name[[i]],
         N[Round[llSortedParas[[i, 1]], 0.0001]],
         N[Round[llSortedParas[[i, 2]], 0.0001]],
         N[Round[llSortedParas[[i, 3]], 0.0001]],
         N[Round[llSortedParas[[i, 4]], 0.0001]],
         llRsq[[i]]},
        {i, 1, Length[name]}
    ];
    Print[""];
    Print[TableForm[summaryTable,
        TableHeadings -> {None, {"温度", "f1", "T2_1 (s)", "f2", "T2_2 (s)", "R²"}}]];

    (* 组合图 *)
    llPlots = Show[
        fplot[[All, 3]],
        FrameLabel -> {
            Style["Time (s)", 34, FontFamily -> "Times New Roman", Bold],
            Style["Relative Echo Intensity (a.u.)", 34, FontFamily -> "Times New Roman", Bold]
        }
    ];

    (* --- 导出 --- *)
    outputDir = FileNameJoin[{baseOutputDir, groupName <> "_双指数拟合_20260610"}];
    Quiet[CreateDirectory[outputDir]];
    SetDirectory[outputDir];
    Print["输出目录: ", outputDir];

    (* Excel *)
    colHeaders = Join[
        {"f1", "T2_1", "f2", "T2_2", "f3", "T2_3"}[[;; Max[Length /@ llSortedParas]]],
        {"R^2"}
    ];
    llDataForExport = MapThread[Append, {llSortedParas, llRsq}];
    dataWithRowNames = MapThread[Prepend, {llDataForExport, name}];
    finalData = Prepend[dataWithRowNames, Prepend[colHeaders, ""]];
    Export[groupName <> "_双指数拟合.xlsx", finalData];
    Print["已导出: ", groupName, "_双指数拟合.xlsx"];

    (* PNG - 高分辨率 *)
    Export[groupName <> "_双指数拟合.png", llPlots, ImageResolution -> 600];
    Print["已导出: ", groupName, "_双指数拟合.png"];

    (* 各温度拟合数据 txt *)
    Do[
        Export[name[[i]] <> "_拟合数据.txt",
            Prepend[data[[i]], {"Time(s)", "NormalizedSignal"}], "Table"];
    , {i, 1, Length[name]}];
    Print["已导出各温度拟合数据 txt"];

    Print[">>>>>> ", groupName, " 处理完成! <<<<<<"];

, {g, 1, Length[sampleGroups]}];

Print[""];
Print["============================================"];
Print["  全部4组样品双指数拟合处理完成!"];
Print["============================================"];
