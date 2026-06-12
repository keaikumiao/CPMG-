(* ============================================================
   纯水 CPMG 单指数拟合脚本
   基于 CPMGLowFitVr3(1).nb 的逻辑
   2026-06-10
   ============================================================ *)

LaunchKernels[];

(* --- 1. 设置目录 --- *)
dir = "/Users/keaikumiao/Desktop/乙醇水/原始数据/NMR数据/Water";
SetDirectory[dir];
Print["工作目录: ", dir];

(* --- 2. 递归读取所有 .Invfit 文件 --- *)
targetFiles = FileNames["*.Invfit", dir, Infinity];
Print["找到 ", Length[targetFiles], " 个 Invfit 文件"];

rawdata = Import[#, "Table"] & /@ targetFiles;

(* 从文件名中提取温度名称 (如 "22℃", "30℃") *)
names = Flatten[StringCases[
    FileBaseName /@ targetFiles,
    RegularExpression["(\\d+\\s*(?:°C|℃))"] -> "$1"
]];
Print["温度: ", names];

(* 时间 (秒): 第一列 / 1000 *)
time = rawdata[[All, All, 1]] / 1000;

(* 归一化信号: 第二列 / 第一行第二列 *)
t2 = rawdata[[All, All, 2]] / rawdata[[All, 1, 2]];

lldata = MapThread[Transpose[{#1, #2}] &, {time, t2}];
ldata = N[#] & /@ lldata;

(* 筛选: 0 < 信号 < 1 *)
datas = Map[Select[#, (0 < #[[2]] < 1) &] &, ldata];

(* --- 3. 颜色定义 --- *)
color = {
    RGBColor["#4E74B4"],  (* 蓝色 *)
    RGBColor["#96D1E0"],  (* 浅蓝 *)
    RGBColor["#FDBCA7"],  (* 粉色 *)
    RGBColor["#E12E40"],  (* 红色 *)
    RGBColor["#C71623"],
    RGBColor["#A90305"],
    RGBColor["#88181C"],
    RGBColor["#6A353A"]
};

(* --- 4. 选择前4个数据集 --- *)
data = datas[[;;4]];
colors = color[[;;4]];
name = names[[;;4]];

(* --- 5. 单指数模型: modelIndex = 1 --- *)
modelIndex = ConstantArray[1, Length[data]];
Print["modelIndex: ", modelIndex];

(* --- 6. 设定绘图范围 --- *)
(* 纯水数据: 时间约0-18秒, 信号从1衰减到~0.0008 *)
(* 对数坐标需要覆盖约3-4个数量级 *)
plotRange = {{0, 14}, {0.0005, 2.0}};

(* --- 7. 定义 fPlot 拟合函数 --- *)
(* 完全复现笔记本中的 fPlot 函数逻辑 *)
fPlot[data_, name_, color_, modelIndex_, Legendloca_] := Module[{
    model, llParameter, lParameter, parameters, point, fit, fuc, line, tau,
    pairs, sortedPairs, para, P, RSquared, Truncate, RsquaredRule
},
    (* 截断函数 *)
    Truncate[x_?NumericQ, n_Integer: 4] := Floor[x * 10^n] / 10^n;

    (* 三个模型: 单指数 / 双指数 / 三指数 *)
    model = {
        f1 * Exp[-t / Subscript[\[Tau], 1]],                                              (* 1: 单指数 *)
        i0 * (f1 * Exp[-t / Subscript[\[Tau], 1]] + (1 - f1) * Exp[-t / Subscript[\[Tau], 2]]),  (* 2: 双指数 *)
        i0 * (f1 * Exp[-t / Subscript[\[Tau], 1]] + f2 * Exp[-t / Subscript[\[Tau], 2]] +
              (1 - f1 - f2) * Exp[-t / Subscript[\[Tau], 3]])                              (* 3: 三指数 *)
    };

    (* 拟合参数 *)
    llParameter = {
        {f1, Subscript[\[Tau], 1]},
        {i0, Subscript[\[Tau], 1], Subscript[\[Tau], 2], f1},
        {i0, Subscript[\[Tau], 1], Subscript[\[Tau], 2], Subscript[\[Tau], 3], f1, f2}
    };

    (* 输出参数列表 *)
    lParameter = {
        {f1, Subscript[\[Tau], 1]},
        {i0, f1, Subscript[\[Tau], 1], 1 - f1, Subscript[\[Tau], 2]},
        {i0, f1, Subscript[\[Tau], 1], f2, Subscript[\[Tau], 2], 1 - f1 - f2, Subscript[\[Tau], 3]}
    };

    (* 参数名称标签 *)
    parameters = {
        {"f1", "\!\(\*SubscriptBox[\(T\), \(2\)]\)"},
        {"i0", "f1", "\!\(\*SubscriptBox[\(T\), \(2\)]\)_1", "f2", "\!\(\*SubscriptBox[\(T\), \(2\)]\)_2"},
        {"i0", "f1", "\!\(\*SubscriptBox[\(T\), \(2\)]\)_1", "f2", "\!\(\*SubscriptBox[\(T\), \(2\)]\)_2",
         "f3", "\!\(\*SubscriptBox[\(T\), \(2\)]\)_3"}
    };

    (* 执行拟合 *)
    fit = FindFit[data, model[[modelIndex]], llParameter[[modelIndex]], t];
    fuc = model[[modelIndex]] /. fit;
    tau = lParameter[[modelIndex]] /. fit;

    (* 计算 R² *)
    Module[{yData, yFit, meanY, SSres, SStot},
        yData = data[[All, 2]];
        meanY = Mean[yData];
        yFit = (model[[modelIndex]] /. fit) /. {t -> data[[All, 1]]};
        SSres = Total[(yData - yFit)^2];
        SStot = Total[(yData - meanY)^2];
        RSquared = N[Truncate[1 - SSres / SStot, 4]];
        RsquaredRule = "\!\(\*SuperscriptBox[\(R\), \(2\)]\)" -> RSquared;
    ];

    (* 数据点绘图 *)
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

    (* 根据 modelIndex 分别处理 *)
    If[modelIndex == 1,
        (* 单指数: 实线 *)
        line = LogPlot[fuc, {t, 0, 14},
            PlotStyle -> Directive[color, AbsoluteThickness[3]],
            PlotLegends -> Placed[
                LineLegend[{Style[name, Black, 20, AbsoluteThickness[3],
                    FontFamily -> "Times New Roman", Bold]},
                    LegendMarkerSize -> {25, 5},
                    LegendMargins -> 1.5],
                Legendloca]
        ];
        pairs = Partition[tau, 2];
        sortedPairs = SortBy[pairs, Last];
        para = Thread[parameters[[modelIndex]] -> Flatten[sortedPairs]];
    ,
        (* 双指数/三指数: 虚线 *)
        line = LogPlot[fuc, {t, 0, 14},
            PlotStyle -> Directive[color, AbsoluteThickness[3], Dashed],
            PlotLegends -> Placed[
                LineLegend[{Style[name, Black, 20, AbsoluteThickness[3],
                    FontFamily -> "Times New Roman", Bold]},
                    LegendMarkerSize -> {25, 5},
                    LegendMargins -> 1.5],
                Legendloca]
        ];
        pairs = Partition[Rest[tau], 2];
        sortedPairs = SortBy[pairs, Last];
        para = Thread[parameters[[modelIndex]] -> Join[{tau[[1]]}, Flatten[sortedPairs]]];
    ];

    (* 追加 R² *)
    para = Append[para, RsquaredRule];

    (* 合并图层 *)
    P = Show[point, line];

    (* 返回: {参数, 排序后的(f,T2)对, 图, R²} *)
    {para, sortedPairs, P, RSquared}
];

(* --- 8. 执行拟合 --- *)
Print["开始单指数拟合..."];
fplot = ParallelMap[
    fPlot[#[[1]], #[[2]], #[[3]], #[[4]], Right] &,
    Transpose[{data, name, colors, modelIndex}]
];

(* 提取结果 *)
llSortedParas = Flatten[#] & /@ fplot[[All, 2]];
llRsq = fplot[[All, 4]];

(* 打印拟合参数 *)
Print["====== 拟合结果 ======"];
Do[
    Print[name[[i]], ": ", fplot[[i, 1]]];
, {i, 1, Length[name]}];

Print["====================="];

(* 组合所有图 *)
llPlots = Show[
    fplot[[All, 3]],
    FrameLabel -> {
        Style["Time (s)", 34, FontFamily -> "Times New Roman", Bold],
        Style["Relative Echo Intensity (a.u.)", 34, FontFamily -> "Times New Roman", Bold]
    }
];

(* --- 9. 导出结果 --- *)
outputDir = "/Users/keaikumiao/Desktop/乙醇水/质子拆分/原始数据/claude处理数据/纯水单指数拟合_20260610";
CreateDirectory[outputDir];
SetDirectory[outputDir];
Print["输出目录: ", outputDir];

(* 准备 Excel 导出数据 *)
fileName = "纯水_单指数拟合";
colHeaders = Join[
    {"f1", "T2_1", "f2", "T2_2", "f3", "T2_3"}[[;; Max[Length /@ llSortedParas]]],
    {"R^2"}
];
Print["列标题: ", colHeaders];

llDataForExport = MapThread[Append, {llSortedParas, llRsq}];
dataWithRowNames = MapThread[Prepend, {llDataForExport, name}];
finalData = Prepend[dataWithRowNames, Prepend[colHeaders, ""]];

(* 导出 Excel *)
Export[fileName <> ".xlsx", finalData];
Print["已导出: ", fileName <> ".xlsx"];

(* 导出图片 (高分辨率) *)
Export[fileName <> ".png", llPlots, ImageResolution -> 600];
Print["已导出: ", fileName <> ".png"];

(* 同时导出拟合数据为 txt 文件 *)
Do[
    Export[name[[i]] <> "_拟合数据.txt",
        Prepend[data[[i]], {"Time(s)", "NormalizedSignal"}], "Table"];
, {i, 1, Length[name]}];

(* 创建汇总的拟合参数表 - 直接从 llSortedParas 提取 (单指数每行为 {f1, T2}) *)
summaryTable = Table[
    {name[[i]],
     llSortedParas[[i, 1]],
     llSortedParas[[i, 2]],
     llRsq[[i]]},
    {i, 1, Length[name]}
];

Print[""];
Print["====== 拟合参数汇总 ======"];
Print[TableForm[summaryTable,
    TableHeadings -> {None, {"温度", "f1", "T2 (s)", "R²"}}]];
Print["=========================="];

Print["处理完成!"];
