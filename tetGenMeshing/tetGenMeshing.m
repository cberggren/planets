%% tetGenMeshing.m
% Multi-material tetrahedral meshing pipeline using GIBBON + iso2mesh.
%
% This script:
% 1) Loads a multi-material surface mesh (triangles + region labels).
% 2) Cleans duplicate/degenerate faces and checks for self-intersections.
% 3) Smooths all surfaces using Laplacian followed by Taubin smoothing.
% 4) Detects and smooths 1D feature edges between materials.
% 5) Computes one interior seed point per material using pointLocationTR.
% 6) Calls runTetGen from GIBBON to tetrahedralize multi-material geometry.

function [meshOut,tetgenOut] = tetGenMeshing(dataFile)

%% ------------------------- User controls ------------------------------
% Global surface smoothing (requested: Laplacian -> Taubin)
numLaplacianIterations   = 12;
lambdaLaplacian          = 0.40;
numTaubinIterations      = 20;
lambdaTaubin             = 0.50;
muTaubin                 = -0.53;

% 1D feature-edge smoothing (Laplacian -> Taubin on edge graph)
numEdgeLaplacianIterations = 8;
numEdgeTaubinIterations    = 12;
edgeLambdaTaubin           = 0.50;
edgeMuTaubin               = -0.53;
featureAngleThresholdDeg   = 30;

% Region seed search
regionShrinkFraction      = 0.95;
maxInteriorPointSearchN   = 4000;
rng(42);

% Quality gate
strictIntersectionCheck = true; % if true, abort when intersections are found

%% -------------------------- Load data ---------------------------------
S = load(dataFile);
assert(isfield(S,'V') && isfield(S,'F') && isfield(S,'C'), ...
    'Input MAT file must include V, F, and C.');

V = S.V;
F = S.F;
C = S.C(:);
assert(size(V,2)==3,'V must be #V x 3.');
assert(size(F,2)==3,'F must be #F x 3.');
assert(numel(C)==size(F,1),'C must have one label per face in F.');

%% ------------------- Basic cleanup and QC -----------------------------
[F,C] = removeDuplicateAndDegenerateFaces(F,C);
[hasIntersections,intersectionInfo] = detectSelfIntersections(F,V);

if hasIntersections
    msg = sprintf(['Input surface contains self-intersections (%s). ' ...
        'TetGen requires a valid PLC without intersecting faces; repair first.'],intersectionInfo);
    if strictIntersectionCheck
        error(msg);
    else
        warning(msg);
    end
end

materialIDs = unique(C(:));
numMaterials = numel(materialIDs);

%% --------------------- Smooth all surfaces ----------------------------
% Pass 1: Laplacian smoothing
Vlap = patchSmooth(F,V,[],struct( ...
    'Method','LAP', ...
    'n',numLaplacianIterations, ...
    'Lambda',lambdaLaplacian));

% Pass 2: Taubin smoothing (volume-shrinkage controlled)
Vsm = patchSmooth(F,Vlap,[],struct( ...
    'Method','Taubin', ...
    'n',numTaubinIterations, ...
    'Lambda',lambdaTaubin, ...
    'Mu',muTaubin));

%% ------------ Extract + smooth 1D material feature edges -------------
E = patchEdges(F,1);
EF = edgeListToTriList(E,F);

isMaterialEdge = false(size(E,1),1);
for q = 1:size(E,1)
    triIDs = EF{q};
    if numel(triIDs) == 2
        isMaterialEdge(q) = C(triIDs(1)) ~= C(triIDs(2));
    end
end

% Also include sharp geometric creases as feature edges.
TR = triangulation(F,Vsm);
FN = faceNormal(TR);
for q = 1:size(E,1)
    triIDs = EF{q};
    if numel(triIDs) == 2
        a = FN(triIDs(1),:);
        b = FN(triIDs(2),:);
        ang = acosd(max(-1,min(1,dot(a,b)/(norm(a)*norm(b)+eps))));
        if ang > featureAngleThresholdDeg
            isMaterialEdge(q) = true;
        end
    end
end

featureEdges = E(isMaterialEdge,:);

% Edge-graph smoothing: Laplacian then Taubin.
Vedge = smoothEdgeGraphLaplacian(Vsm,featureEdges,numEdgeLaplacianIterations);
Vfinal = smoothEdgeGraphTaubin(Vedge,featureEdges,numEdgeTaubinIterations, ...
    edgeLambdaTaubin,edgeMuTaubin);

%% ------------- Build material closed surfaces for seeds --------------
regionPoints = zeros(numMaterials,3);
for k = 1:numMaterials
    m = materialIDs(k);
    Fm = F(C==m,:);
    assert(~isempty(Fm),'Material %d has no faces.',m);

    [regionPoints(k,:), ok] = findInteriorPointForRegion(Vfinal,Fm, ...
        regionShrinkFraction,maxInteriorPointSearchN);

    if ~ok
        error(['Failed to find interior seed for material %d. ' ...
               'Check watertightness/orientation of this material surface.'],m);
    end
end

%% ----------------------- TetGen via GIBBON ---------------------------
regionA = [regionPoints materialIDs(:)]; % [x y z regionID]

inputStruct = struct;
inputStruct.stringOpt = '-pq1.2AaY';
inputStruct.Faces     = F;
inputStruct.Nodes     = Vfinal;
inputStruct.regionA   = regionA;
inputStruct.modelName = 'tetGenMeshing_model';

tetgenOut = runTetGen(inputStruct);

meshOut = struct;
meshOut.V            = Vfinal;
meshOut.F            = F;
meshOut.C            = C;
meshOut.featureEdges = featureEdges;
meshOut.regionPoints = regionPoints;
meshOut.intersectionCheck = intersectionInfo;

end

%% =====================================================================
function [Fclean,Cclean] = removeDuplicateAndDegenerateFaces(F,C)
Fsorted = sort(F,2);
keepNonDeg = Fsorted(:,1)~=Fsorted(:,2) & Fsorted(:,2)~=Fsorted(:,3);
F = F(keepNonDeg,:);
C = C(keepNonDeg,:);
Fsorted = Fsorted(keepNonDeg,:);

[~,ia] = unique(Fsorted,'rows','stable');
Fclean = F(ia,:);
Cclean = C(ia,:);
end

%% =====================================================================
function [hasIntersections,info] = detectSelfIntersections(F,V)
hasIntersections = false;
info = 'not checked';

% Prefer dedicated helpers if available in the MATLAB path.
if exist('triSurfSelfIntersect','file')==2
    out = triSurfSelfIntersect(F,V);
    if islogical(out)
        hasIntersections = any(out(:));
        info = sprintf('triSurfSelfIntersect logical=%d',hasIntersections);
    else
        hasIntersections = ~isempty(out);
        info = sprintf('triSurfSelfIntersect pairs=%d',size(out,1));
    end
    return;
end

if exist('surfselfintersect','file')==2
    out = surfselfintersect(V,F);
    if isempty(out)
        hasIntersections = false;
        info = 'surfselfintersect pairs=0';
    else
        hasIntersections = true;
        info = sprintf('surfselfintersect pairs=%d',size(out,1));
    end
    return;
end

info = ['intersection checker function not found (triSurfSelfIntersect/surfselfintersect). ' ...
        'Proceeding without explicit intersection detection'];
warning(info);
end

%% =====================================================================
function Vout = smoothEdgeGraphLaplacian(Vin,featureEdges,numIter)
Vout = Vin;
if isempty(featureEdges) || numIter<=0
    return;
end

A = sparse([featureEdges(:,1);featureEdges(:,2)], ...
           [featureEdges(:,2);featureEdges(:,1)], ...
           1,size(Vin,1),size(Vin,1));
featureVertices = unique(featureEdges(:));

for it = 1:numIter
    Vold = Vout;
    for vk = featureVertices(:)'
        nbr = find(A(vk,:));
        if ~isempty(nbr)
            Vout(vk,:) = mean(Vold(nbr,:),1);
        end
    end
end
end

%% =====================================================================
function Vout = smoothEdgeGraphTaubin(Vin,featureEdges,numIter,lambda,mu)
Vout = Vin;
if isempty(featureEdges) || numIter<=0
    return;
end

A = sparse([featureEdges(:,1);featureEdges(:,2)], ...
           [featureEdges(:,2);featureEdges(:,1)], ...
           1,size(Vin,1),size(Vin,1));
featureVertices = unique(featureEdges(:));

for it = 1:numIter
    Vold = Vout;
    L = zeros(size(Vin,1),3);
    for vk = featureVertices(:)'
        nbr = find(A(vk,:));
        if ~isempty(nbr)
            L(vk,:) = mean(Vold(nbr,:),1)-Vold(vk,:);
        end
    end
    V1 = Vold + lambda*L;

    L2 = zeros(size(Vin,1),3);
    for vk = featureVertices(:)'
        nbr = find(A(vk,:));
        if ~isempty(nbr)
            L2(vk,:) = mean(V1(nbr,:),1)-V1(vk,:);
        end
    end
    Vout = V1 + mu*L2;
end
end

%% =====================================================================
function [pInside,ok] = findInteriorPointForRegion(V,Fm,shrinkFrac,maxN)
ok = false;
pInside = [NaN NaN NaN];

vm = unique(Fm(:));
Vc = V(vm,:);
cent = mean(Vc,1);

numCand = min(maxN,size(Vc,1));
idx = randperm(size(Vc,1),numCand);
Pcand = cent + shrinkFrac*(Vc(idx,:)-cent);

TRm = triangulation(Fm,V);
[ti,~] = pointLocationTR(TRm,Pcand); %#ok<ASGLU>
insideMask = ~isnan(ti);
if any(insideMask)
    pInside = Pcand(find(insideMask,1,'first'),:);
    ok = true;
    return;
end

bbMin = min(Vc,[],1);
bbMax = max(Vc,[],1);
Pr = bbMin + rand(maxN,3).*(bbMax-bbMin);
[ti2,~] = pointLocationTR(TRm,Pr); %#ok<ASGLU>
insideMask2 = ~isnan(ti2);
if any(insideMask2)
    pInside = Pr(find(insideMask2,1,'first'),:);
    ok = true;
end
end

%% =====================================================================
function EF = edgeListToTriList(E,F)
M = containers.Map('KeyType','char','ValueType','any');
for t = 1:size(F,1)
    tri = F(t,:);
    eTri = sort([tri([1 2]); tri([2 3]); tri([1 3])],2);
    for r = 1:3
        key = sprintf('%d_%d',eTri(r,1),eTri(r,2));
        if M.isKey(key)
            M(key) = [M(key) t]; %#ok<AGROW>
        else
            M(key) = t;
        end
    end
end

EF = cell(size(E,1),1);
for q = 1:size(E,1)
    es = sort(E(q,:));
    key = sprintf('%d_%d',es(1),es(2));
    if M.isKey(key)
        EF{q} = M(key);
    else
        EF{q} = [];
    end
end
end
