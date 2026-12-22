function [d,path]=Dijk_m(num,goal,temp)
% DIJK_M Single-source shortest-path solver via standard Dijkstra's algorithm.
%
%   [d, path] = DIJK_M(num, goal, temp) computes the minimum cumulative
%   travel cost (e.g., transit time in days) and predecessor tree from a
%   single source node to all reachable nodes in a directed weighted graph.
%   This solver is used as the core shortest-path engine in the two-way and
%   four-directional (4D) river plume tracking framework.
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
%       d    - [1 x num] row vector of minimum cumulative travel costs from
%              node temp to each node. Both the origin node (temp) and
%              unreachable nodes have a value of 0.
%       path - [1 x num] row vector storing the immediate predecessor node
%              index along the optimal path to each node. Both the origin
%              node and unreachable nodes have a value of 0.
%
%   NOTES:
%       - This implementation performs a direct scan over settled and
%         unsettled node sets at each iteration, with O(num^3) worst-case
%         time complexity. For larger grids, consider Dijk_m_heap.m.
%       - Progress is printed to the command window in 10% increments.
%
%   SEE ALSO:
%       Dijk_m_heap
%
%   REFERENCES:
%       Dijkstra, E. W. (1959). A note on two problems in connexion with
%           graphs. Numerische Mathematik, 1(1), 269-271.
%       Ma, Z., & Fok, H. S. (2023). Gravimetry-based terrigenous
%           freshwater extension in the southwestern South China Sea and
%           its response to monsoon under ENSO. Science of the Total
%           Environment, 857, 159583.
%       Fok, H. S., & Ma, Z. (2026). Satellite gravimetric determination of
%           far-field Mekong River plume transit pattern modulated by ENSO.
%           Science China Earth Sciences, 69(7), 2694-2706.

disp('Process: Begin. Please wait.')
tic

% Initialize node status flags, cumulative travel costs, and predecessor array
pb(1:length(goal))=0;pb(temp)=1; % Settled-node indicator: 1 = finalized, 0 = unsettled
d(1:length(goal))=0;             % Shortest cumulative cost from source to each node
path(1:length(goal))=0;          % Predecessor node index along the shortest path
loop=0;state=1;newpoint=1;       % Iteration counter, progress milestone, and non-zero sentinel

% Iteratively settle the unsettled node with the smallest cumulative cost
while sum(pb)<num && newpoint~=0
    newpoint=0;
    proce=floor(loop*10/num);
    if proce==state
        disp(['Process: ' num2str(state) '0%.'])
        state=state+1;
        toc
    end
    
    loop=loop+1;
    tb=find(pb==0); % Indices of currently unsettled nodes
    fb=find(pb);    % Indices of already settled nodes
    min=inf;
    
    % Evaluate candidate edges from every settled node to every unsettled node
    for i=1:length(fb)
        for j=1:length(tb)
            
            plus=d(fb(i))+goal(fb(i),tb(j)); % Candidate cumulative cost via settled node fb(i)
            if(plus<min)
                min=d(fb(i))+goal(fb(i),tb(j));
                lastpoint=fb(i);
                newpoint=tb(j);
            end
            
        end
    end
    
    % Terminate early if no remaining unsettled nodes are reachable
    if newpoint==0
        break
    end
    
    % Finalize the newly selected node and record its predecessor
    d(newpoint)=min;
    pb(newpoint)=1;
    path(newpoint)=lastpoint;
end

disp('Process: Done.')
toc
end
