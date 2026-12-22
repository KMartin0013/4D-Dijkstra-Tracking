function [dis,path] = Dijk_m_heap(num,goal,temp)
% DIJK_M_HEAP Min-heap accelerated single-source Dijkstra's algorithm.
%
%   [dis, path] = DIJK_M_HEAP(num, goal, temp) computes the minimum
%   cumulative travel cost (e.g., transit time in days) and predecessor
%   tree from a single source node to all reachable nodes in a directed
%   weighted graph using a custom binary min-heap priority queue.
%   This solver provides a drop-in, faster alternative to Dijk_m.m for the
%   two-way and four-directional (4D) river plume tracking framework.
%
%   INPUTS:
%       num  - Scalar positive integer specifying the total number of graph
%              nodes (num = size(goal, 1)).
%       goal - [num x num] directed edge-cost adjacency matrix, where
%              goal(i, j) is the non-negative travel cost from node i to
%              node j. Use 0 on the main diagonal (i == j) and Inf for
%              inadmissible, upstream, land, or non-adjacent transitions.
%       temp - Scalar positive integer specifying the linear index of the
%              starting (origin/estuary) node (1 <= temp <= num).
%
%   OUTPUTS:
%       dis  - [1 x num] row vector of minimum cumulative travel costs from
%              node temp to each node. Both the origin node (temp) and
%              unreachable nodes are returned as 0 (matching Dijk_m.m).
%       path - [1 x num] row vector storing the immediate predecessor node
%              index along the optimal path to each node. Both the origin
%              node and unreachable nodes have a value of 0.
%
%   SEE ALSO:
%       Dijk_m
%
%   REFERENCES:
%       Heap-based MATLAB Dijkstra template adapted from:
%           https://blog.csdn.net/shengsikandan/article/details/105460115
%       Dijkstra, E. W. (1959). A note on two problems in connexion with
%           graphs. Numerische Mathematik, 1(1), 269-271.
%       Ma, Z., & Fok, H. S. (2023). Gravimetry-based terrigenous
%           freshwater extension in the southwestern South China Sea and
%           its response to monsoon under ENSO. Science of the Total
%           Environment, 857, 159583.
%       Fok, H. S., & Ma, Z. (2026). Satellite gravimetric determination of
%           far-field Mekong River plume transit pattern modulated by ENSO.
%           Science China Earth Sciences, 69(7), 2694-2706.

D=goal;
n = num;
path(1:num)=0;

tic
% -------------------------------------------------------------------------
% Build adjacency list container as a cell array.
% Each non-empty entry node{i, k} stores a 2-element cell {j; D(i, j)}:
%   1st element: target neighbor node index j
%   2nd element: directed edge cost (travel time) from node i to node j
% -------------------------------------------------------------------------
node = {};
for i = 1:n
    k = 1;
    for j = 1:n
        if D(i,j) < inf && D(i,j) ~=0
            node{i,k} = {j;D(i,j)};
            k = k + 1;
        end
    end
end

dis = ones(n)*inf; % Distance matrix initialized to Inf

% -------------------------------------------------------------------------
% Core min-heap Dijkstra search from the single source node s = temp
% -------------------------------------------------------------------------
s = temp;
% for s = 1:n  % Uncomment for all-pairs shortest paths
    dis(s,s) = 0;
    hp = make_heap({});      % Initialize an empty min-heap
    hp = push(hp,s,0);       % Push source node with zero cumulative cost
    while ~isempty(hp)
        % Extract the node with the smallest tentative distance
        tmpid = cell2mat(hp{1}(1));
        tmpd = cell2mat(hp{1}(2));
        hp = pop(hp);
        
        % Relax all outgoing edges from node tmpid
        i = 1;
        n = length({node{tmpid,:}});
        while i <= n && ~isempty(cell2mat(node{tmpid,i}))
            pos = cell2mat(node{tmpid,i}(1));
            ds = tmpd + cell2mat(node{tmpid,i}(2));
            if dis(s,pos) > ds
                dis(s,pos) = ds;
                hp = push(hp,pos,ds);
                
                path(pos)=tmpid; % Record predecessor along the improved path
            end
            i = i + 1;
        end
    end  
% end
% -------------------------------------------------------------------------

% Extract single-source distance row and set unreachable entries to 0
dis=dis(temp,:);

dis(dis==inf)=0;

toc
end

% =========================================================================
% Local Binary Min-Heap Helper Functions
% =========================================================================

function a = swap(a,i,j)
% SWAP Exchange two elements at positions i and j in the heap cell array.
    t = a{i};
    a{i} = a{j};
    a{j} = t;
end

function a = shiftdown(a,i)
% SHIFTDOWN Restore min-heap ordering by sifting element i downward.
    n = length(a);
    if 2*i <= n && 2*i+1 <= n && i <= n
        if cell2mat(a{i}(2)) > cell2mat(a{2*i}(2))
            a = swap(a,i,2*i);
            a = shiftdown(a,2*i);
        end
        if cell2mat(a{i}(2)) > cell2mat(a{2*i+1}(2))
            a = swap(a,i,2*i+1);
            a = shiftdown(a,2*i+1);
        end
    elseif 2*i <= n
        if cell2mat(a{i}(2)) > cell2mat(a{2*i}(2))
            a = swap(a,i,2*i);
            a = shiftdown(a,2*i);
        end
    end
end

function a = make_heap(a)
% MAKE_HEAP Build a min-heap from an arbitrary cell array.
    n = length(a);
    for i = floor(n/2):-1:1
        a = shiftdown(a,i);
    end
end

function a = pop(a)
% POP Remove the root (minimum-cost) element from the min-heap.
    a(1) = [];
    n = length(a);
    a = shiftdown(a,1);
end

function a = push(a,id,value)
% PUSH Insert a {node_id; cumulative_cost} element and sift upward.
    n = length(a)+1;
    a{n} = {id;value};
    n = length(a);
    while n>=2
        parent = floor(n/2);
        if cell2mat(a{n}(2)) < cell2mat(a{parent}(2))
            a = swap(a,parent,n);
        end
        n = parent;
    end
end
