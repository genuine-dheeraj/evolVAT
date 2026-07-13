clc;
clear all;
close all;

all_edges_t01=readmatrix('birthdeath.t01.edges.csv','FileType','text');

all_nodes_t01=unique(reshape(all_edges_t01(:,1:2),1,[]));
node_cluster_labels_t01=zeros(length(all_nodes_t01),1)+NaN;

fid = fopen('birthdeath.t01.comm', 'r');
cluster_id=0;
while ~feof(fid)
    cluster_id=cluster_id+1;
    tline = fgetl(fid);
    if ~ischar(tline), break, end 
    entries = str2double(strsplit(tline));
    for i=1:length(entries)-1
        node_cluster_labels_t01(entries(i),1)=cluster_id;
    end
end
fclose(fid);

% G_1 = graph(all_edges_t01(:,1), all_edges_t01(:,2));
% h_1 = plot(G_1);
% layout(h_1,'force3')
% view(3)
% h_1.NodeCData=node_cluster_labels_t01;


all_edges_t02=readmatrix('birthdeath.t02.edges.csv','FileType','text');

all_nodes_t02=unique(reshape(all_edges_t02(:,1:2),1,[]));
node_cluster_labels_t02=zeros(length(all_nodes_t02),1)+NaN;

fid = fopen('birthdeath.t02.comm', 'r');
cluster_id=0;
while ~feof(fid)
    cluster_id=cluster_id+1;
    tline = fgetl(fid);
    if ~ischar(tline), break, end 
    entries = str2double(strsplit(tline));
    for i=1:length(entries)-1
        node_cluster_labels_t02(entries(i),1)=cluster_id;
    end
end
fclose(fid);

% G_2 = graph(all_edges_t02(:,1), all_edges_t02(:,2));
% h_2 = plot(G_2);
% layout(h_2,'force3')
% view(3)
% h_2.NodeCData=node_cluster_labels_t02;



all_edges_t03=readmatrix('birthdeath.t03.edges.csv','FileType','text');

all_nodes_t03=unique(reshape(all_edges_t03(:,1:2),1,[]));
node_cluster_labels_t03=zeros(length(all_nodes_t03),1)+NaN;

fid = fopen('birthdeath.t03.comm', 'r');
cluster_id=0;
while ~feof(fid)
    cluster_id=cluster_id+1;
    tline = fgetl(fid);
    if ~ischar(tline), break, end 
    entries = str2double(strsplit(tline));
    for i=1:length(entries)-1
        node_cluster_labels_t03(entries(i),1)=cluster_id;
    end
end
fclose(fid);

% G_3 = graph(all_edges_t01(:,3), all_edges_t01(:,3));
% h_3 = plot(G_3);
% layout(h_3,'force3')
% view(3)
% h_3.NodeCData=node_cluster_labels_t03;



all_edges_t04=readmatrix('birthdeath.t04.edges.csv','FileType','text');

all_nodes_t04=unique(reshape(all_edges_t04(:,1:2),1,[]));
node_cluster_labels_t04=zeros(length(all_nodes_t04),1)+NaN;

fid = fopen('birthdeath.t04.comm', 'r');
cluster_id=0;
while ~feof(fid)
    cluster_id=cluster_id+1;
    tline = fgetl(fid);
    if ~ischar(tline), break, end 
    entries = str2double(strsplit(tline));
    for i=1:length(entries)-1
        node_cluster_labels_t04(entries(i),1)=cluster_id;
    end
end
fclose(fid);

% G_4 = graph(all_edges_t04(:,1), all_edges_t04(:,2));
% h_4 = plot(G_4);
% layout(h_4,'force3')
% view(3)
% h_4.NodeCData=node_cluster_labels_t04;



all_edges_t05=readmatrix('birthdeath.t05.edges.csv','FileType','text');

all_nodes_t05=unique(reshape(all_edges_t05(:,1:2),1,[]));
node_cluster_labels_t05=zeros(length(all_nodes_t05),1)+NaN;

fid = fopen('birthdeath.t05.comm', 'r');
cluster_id=0;
while ~feof(fid)
    cluster_id=cluster_id+1;
    tline = fgetl(fid);
    if ~ischar(tline), break, end 
    entries = str2double(strsplit(tline));
    for i=1:length(entries)-1
        node_cluster_labels_t05(entries(i),1)=cluster_id;
    end
end
fclose(fid);

% G_5 = graph(all_edges_t05(:,1), all_edges_t05(:,2));
% h_5 = plot(G_5);
% layout(h_5,'force3')
% view(3)
% h_5.NodeCData=node_cluster_labels_t05;

