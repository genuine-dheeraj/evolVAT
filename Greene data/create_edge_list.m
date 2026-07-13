clc;
clear all;
close all;

t_1_edges=table2array(readtable('birthdeath.t01.edges.csv'));
all_edges=[t_1_edges zeros(length(t_1_edges),1)];

t_2_edges=table2array(readtable('birthdeath.t02.edges.csv'));
all_edges=[all_edges;[t_2_edges zeros(length(t_2_edges),1)+1]];

t_3_edges=table2array(readtable('birthdeath.t03.edges.csv'));
all_edges=[all_edges;[t_3_edges zeros(length(t_3_edges),1)+2]];

t_4_edges=table2array(readtable('birthdeath.t04.edges.csv'));
all_edges=[all_edges;[t_4_edges zeros(length(t_4_edges),1)+3]];

t_5_edges=table2array(readtable('birthdeath.t05.edges.csv'));
all_edges=[all_edges;[t_5_edges zeros(length(t_5_edges),1)+4]];

all_edges=[all_edges zeros(length(all_edges),1)];

all_nodes=unique(reshape(all_edges(:,1:2),1,[]));
node_cluster_labels=zeros(length(all_nodes),5)+NaN;

fid = fopen('birthdeath.t01.comm', 'r');
cluster_id=0;
while ~feof(fid)
    cluster_id=cluster_id+1;
    tline = fgetl(fid);
    if ~ischar(tline), break, end 
    entries = str2double(strsplit(tline));
    for i=1:length(entries)-1
        node_cluster_labels(entries(i),1)=cluster_id;
    end
end
fclose(fid);

fid = fopen('birthdeath.t02.comm', 'r');
cluster_id=0;
while ~feof(fid)
    cluster_id=cluster_id+1;
    tline = fgetl(fid);
    if ~ischar(tline), break, end 
    entries = str2double(strsplit(tline));
    for i=1:length(entries)-1
        node_cluster_labels(entries(i),2)=cluster_id;
    end
end
fclose(fid);

fid = fopen('birthdeath.t03.comm', 'r');
cluster_id=0;
while ~feof(fid)
    cluster_id=cluster_id+1;
    tline = fgetl(fid);
    if ~ischar(tline), break, end 
    entries = str2double(strsplit(tline));
    for i=1:length(entries)-1
        node_cluster_labels(entries(i),3)=cluster_id;
    end
end
fclose(fid);

fid = fopen('birthdeath.t04.comm', 'r');
cluster_id=0;
while ~feof(fid)
    cluster_id=cluster_id+1;
    tline = fgetl(fid);
    if ~ischar(tline), break, end 
    entries = str2double(strsplit(tline));
    for i=1:length(entries)-1
        node_cluster_labels(entries(i),4)=cluster_id;
    end
end
fclose(fid);

fid = fopen('birthdeath.t05.comm', 'r');
cluster_id=0;
while ~feof(fid)
    cluster_id=cluster_id+1;
    tline = fgetl(fid);
    if ~ischar(tline), break, end 
    entries = str2double(strsplit(tline));
    for i=1:length(entries)-1
        node_cluster_labels(entries(i),5)=cluster_id;
    end
end
fclose(fid);

writematrix([all_nodes' node_cluster_labels],'node_cluster_labels.csv');