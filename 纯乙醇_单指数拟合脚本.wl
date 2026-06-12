(* ============================================================
   纯乙醇 CPMG 单指数拟合脚本 (修复版)
   基于 CPMGLowFitVr3(1).nb 的 Vr.2 逻辑
   处理: 纯乙醇 (22°C/30°C/40°C/50°C)
   modelIndex = 1 (单指数)
   修复: 使用 Map 替代 ParallelMap, 全程绝对路径
   2026-06-11
   ============================================================ *)

(* --- 定义 fPlot 拟合函数 --- *)
fPlot[data_, name_, color_, modelIndex_, Legendloca_, plotRange_] := Module[{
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

(* --- 颜色定义 --- *)
color = {
    RGBColor["#4E74B4"],  (* 22°C *)
    RGBColor["#96D1E0"],  (* 30°C *)
    RGBColor["#FDBCA7"],  (* 40°C *)
    RGBColor["#E12E40"]   (* 50°C *)
};

(* --- 数据目录 --- *)
dataDir = "/Users/keaikumiao/Desktop/乙醇水/原始数据/NMR数据/乙醇";
baseOutputDir = "/Users/keaikumiao/Desktop/乙醇水/质子拆分/原始数据/claude处理数据";

Print[">>>>>> 处理纯乙醇 - 单指数拟合 <<<<<<"];
Print["数据目录: ", dataDir];

(* --- 步骤1: 查找 Invfit 文件 --- *)
targetFiles = FileNames["*.Invfit", dataDir, Infinity];
Print["步骤1 - 找到 ", Length[targetFiles], " 个 Invfit 文件"];
If[Length[targetFiles] == 0,
    Print["错误: 未找到任何 Invfit 文件, 脚本终止!"];
    Abort[];
];
Print["  文件列表: ", targetFiles];

(* --- 步骤2: 读取数据 --- *)
rawdata = Import[#, "Table"] & /@ targetFiles;
Print["步骤2 - 成功读取 ", Length[rawdata], " 个数据集"];
Print["  各数据集行数: ", Length /@ rawdata];
Print["  首个数据集前3行: ", Take[rawdata[[1]], 3]];

(* --- 步骤3: 提取温度名称 --- *)
names = Flatten[StringCases[
    FileBaseName /@ targetFiles,
    RegularExpression["(\\d+(?:\\.\\d+)?\\s*(?:°C|℃))"] -> "$1"
]];
Print["步骤3 - 提取温度: ", names];
If[Length[names] == 0,
    Print["错误: 未能提取温度名称, 脚本终止!"];
    Abort[];
];

(* --- 步骤4: 时间转换和归一化 --- *)
time = rawdata[[All, All, 1]] / 1000;
t2 = rawdata[[All, All, 2]] / rawdata[[All, 1, 2]];
lldata = MapThread[Transpose[{#1, #2}] &, {time, t2}];
ldata = N[#] & /@ lldata;
Print["步骤4 - 归一化完成, 首个数据集前3行: ", Take[ldata[[1]], 3]];

(* --- 步骤5: 筛选有效数据点 --- *)
datas = Map[Select[#, (0 < #[[2]] < 1) &] &, ldata];
Print["步骤5 - 筛选后各数据集行数: ", Length /@ datas];

(* --- 步骤6: 取前4个数据集 --- *)
data = datas[[;;4]];
colors = color[[;;4]];
name = names[[;;4]];
Print["步骤6 - 处理温度: ", name];
Print["  各温度数据点数: ", Length /@ data];

(* --- 步骤7: 单指数拟合 --- *)
modelIndex = ConstantArray[1, Length[data]];
Print["步骤7 - 模型: 单指数拟合 (modelIndex = 1)"];

(* 坐标轴范围 *)
plotRange = {{0, 14}, {0.0002, 2.0}};

Print["开始拟合 (使用 Map)..."];
fplot = Map[
    fPlot[#[[1]], #[[2]], #[[3]], #[[4]], Right, plotRange] &,
    Transpose[{data, name, colors, modelIndex}]
];
Print["拟合完成! 获得 ", Length[fplot], " 个结果"];

llSortedParas = Flatten[#] & /@ fplot[[All, 2]];
llRsq = fplot[[All, 4]];

(* --- 打印拟合结果 --- *)
Print[""];
Print["====== 纯乙醇 单指数拟合结果 ======"];
Do[
    Print[">> ", name[[i]], ":"];
    Print["   ", fplot[[i, 1]]];
, {i, 1, Length[name]}];

(* --- 汇总表 --- *)
summaryTable = Table[
    {name[[i]],
     N[Round[llSortedParas[[i, 1]], 0.0001]],
     N[Round[llSortedParas[[i, 2]], 0.0001]],
     llRsq[[i]]},
    {i, 1, Length[name]}
];
Print[""];
Print[TableForm[summaryTable,
    TableHeadings -> {None, {"温度", "f1", "T2 (s)", "R²"}}]];

(* --- 组合图 --- *)
llPlots = Show[
    fplot[[All, 3]],
    FrameLabel -> {
        Style["Time (s)", 34, FontFamily -> "Times New Roman", Bold],
        Style["Relative Echo Intensity (a.u.)", 34, FontFamily -> "Times New Roman", Bold]
    }
];

(* --- 导出结果 --- *)
outputDir = FileNameJoin[{baseOutputDir, "纯乙醇_单指数拟合_20260610"}];
Print[""];
Print["创建输出目录: ", outputDir];
If[! DirectoryQ[outputDir], CreateDirectory[outputDir]];
Print["输出目录已就绪"];

(* 导出 Excel *)
colHeaders = Join[
    {"f1", "T2", "f2", "T2_2", "f3", "T2_3"}[[;; Max[Length /@ llSortedParas]]],
    {"R^2"}
];
llDataForExport = MapThread[Append, {llSortedParas, llRsq}];
dataWithRowNames = MapThread[Prepend, {llDataForExport, name}];
finalData = Prepend[dataWithRowNames, Prepend[colHeaders, ""]];
Export[FileNameJoin[{outputDir, "纯乙醇_单指数拟合.xlsx"}], finalData];
Print["已导出: 纯乙醇_单指数拟合.xlsx"];

(* 导出高分辨率 PNG *)
Export[FileNameJoin[{outputDir, "纯乙醇_单指数拟合.png"}], llPlots, ImageResolution -> 600];
Print["已导出: 纯乙醇_单指数拟合.png"];

(* 导出各温度拟合数据 txt *)
Do[
    Export[FileNameJoin[{outputDir, name[[i]] <> "_拟合数据.txt"}],
        Prepend[data[[i]], {"Time(s)", "NormalizedSignal"}], "Table"];
, {i, 1, Length[name]}];
Print["已导出各温度拟合数据 txt"];

Print[""];
Print[">>>>>> 纯乙醇单指数拟合全部完成! <<<<<<"];
Print["输出文件:"];
Print["  - ", outputDir, "/纯乙醇_单指数拟合.xlsx"];
Print["  - ", outputDir, "/纯乙醇_单指数拟合.png"];
Do[
    Print["  - ", outputDir, "/", name[[i]], "_拟合数据.txt"];
, {i, 1, Length[name]}];
