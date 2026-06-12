(* ============================================================
   Origin CSV 导出 v4 - 用 SetDirectory 避免沙箱目录遍历问题
   ============================================================ *)

LaunchKernels[];

fitOneSample[data_, modelIndex_] := Module[{model, llParameter, fit},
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
    fit = FindFit[data, model[[modelIndex]], llParameter[[modelIndex]], t];
    model[[modelIndex]] /. fit
];

processGroup[groupName_, dataDir_, outputDir_, modelIdx_] := Module[{
    targetFiles, rawdata, names, time, t2, lldata, ldata, datas, data, name,
    fuc, expData, tempName, maxTime, originData, smoothTime, smoothFit,
    fitAtExp, smoothOriginData, i
},
    Print[">> ", groupName, " (", If[modelIdx == 1, "单", "双"], "指数)"];

    targetFiles = FileNames["*.Invfit", dataDir, Infinity];
    If[Length[targetFiles] == 0,
        Print["   ⚠ 未找到文件! dir=", dataDir]; Return[]
    ];
    Print["   ", Length[targetFiles], " 个文件"];

    rawdata = Import[#, "Table"] & /@ targetFiles;

    names = Flatten[StringCases[
        FileBaseName /@ targetFiles,
        RegularExpression["(\\d+(?:\\.\\d+)?\\s*(?:°C|℃))"] -> "$1"
    ]];

    time = rawdata[[All, All, 1]] / 1000;
    t2 = rawdata[[All, All, 2]] / rawdata[[All, 1, 2]];
    lldata = MapThread[Transpose[{#1, #2}] &, {time, t2}];
    ldata = N[#] & /@ lldata;
    datas = Map[Select[#, (0 < #[[2]] < 1) &] &, ldata];

    data = datas[[;; Min[4, Length[datas]]]];
    name = names[[;; Min[4, Length[names]]]];

    Do[
        fuc = fitOneSample[data[[i]], modelIdx];
        expData = data[[i]];
        tempName = name[[i]];
        maxTime = Max[expData[[All, 1]]];

        (* 实验点上的拟合值 *)
        fitAtExp = Table[fuc /. t -> pt[[1]], {pt, expData}];

        (* CSV 1: 实验散点+拟合值 *)
        originData = Table[
            {expData[[j, 1]], expData[[j, 2]], fitAtExp[[j]]},
            {j, 1, Length[expData]}
        ];
        Export[
            tempName <> "_实验与拟合.csv",
            Prepend[originData, {"Time(s)", "Signal", "FittedCurve"}], "CSV"
        ];

        (* CSV 2: 密集拟合曲线 200点 *)
        smoothTime = Range[0, Ceiling[maxTime, 1], Ceiling[maxTime, 1]/199];
        smoothFit = Table[fuc /. t -> tt, {tt, smoothTime}];
        smoothOriginData = Transpose[{smoothTime, smoothFit}];
        Export[
            tempName <> "_拟合曲线.csv",
            Prepend[smoothOriginData, {"Time(s)", "FittedCurve"}], "CSV"
        ];

        Print["   ✓ ", tempName];
    , {i, 1, Length[name]}];
];

(* ================================================================ *)
base = "/Users/keaikumiao/Desktop/乙醇水";
nmr  = base <> "/原始数据/NMR数据";
need = base <> "/原始数据/NMR数据/需要处理的数据";
out  = base <> "/质子拆分/原始数据";

(* 创建输出目录 *)
originDir = out <> "/origin拟合元数据";
Quiet[CreateDirectory[originDir]];
Print["输出: ", originDir];

(* ---- 第一批: NMR数据根目录下 ---- *)
processGroup["纯水",    nmr <> "/Water",    originDir <> "/纯水",    1];
processGroup["乙醇1水9", nmr <> "/乙醇1水9", originDir <> "/乙醇1水9", 2];
processGroup["乙醇2水8", nmr <> "/乙醇2水8", originDir <> "/乙醇2水8", 2];
processGroup["乙醇3水7", nmr <> "/乙醇3水7", originDir <> "/乙醇3水7", 2];
processGroup["乙醇4水6", nmr <> "/乙醇4水6", originDir <> "/乙醇4水6", 2];

(* ---- 第二批: 需要处理的数据 ---- *)
needGroups = {
    {"纯乙醇",  "乙醇",  1},
    {"纯重水",  "重水",  1},
    {"乙醇1重水9","乙醇1重水9",2},
    {"乙醇2重水8","乙醇2重水8",2},
    {"乙醇3重水7","乙醇3重水7",2},
    {"乙醇4重水6","乙醇4重水6",2},
    {"乙醇5水5",  "乙醇5水5",  2},
    {"乙醇5重水5","乙醇5重水5",2},
    {"乙醇6水4",  "乙醇6水4",  2},
    {"乙醇6重水4","乙醇6重水4",2},
    {"乙醇7水3",  "乙醇7水3",  2},
    {"乙醇7重水3","乙醇7重水3",2},
    {"乙醇8水2",  "乙醇8水2",  2},
    {"乙醇8重水2","乙醇8重水2",2},
    {"乙醇9水1",  "乙醇9水1",  2},
    {"乙醇9重水1","乙醇9重水1",2}
};

Do[
    processGroup[g[[1]], need <> "/" <> g[[2]], originDir <> "/" <> g[[1]], g[[3]]],
    {g, needGroups}
];

Print[""];
Print["============================================"];
Print["  全部完成! 每组温度 2 个 CSV:"];
Print["    *_实验与拟合.csv   散点 + 拟合值"];
Print["    *_拟合曲线.csv     密集平滑曲线(200点)"];
Print["  位置: ", originDir];
Print["============================================"];
