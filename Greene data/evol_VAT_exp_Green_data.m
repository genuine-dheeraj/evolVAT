clc;
clear all;
close all;

all_timestamp_vat_mst=[];

%Parameters
K=50;

% t=1 (first time stamp)

t_1_edges=table2array(readtable('birthdeath.t01.edges.csv'));
fid = fopen('birthdeath.t01.comm', 'r');
cluster_id=0;
node_cluster_labels=[];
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

G = graph(t_1_edges(:,1),t_1_edges(:,2));
t01_distance_matrix=distances(G);

idx=all_time_dataset_with_birth_death(:,2)==1;
X=all_time_dataset_with_birth_death(idx,:);

% Create K-D Tree
Mdl = KDTreeSearcher(X);
[nn_idx,nn_K_dist] = knnsearch(Mdl,X,'K',K);

% Create MST
this_timestamp_vat_mst=create_mst(X,nn_idx,nn_K_dist,K);
this_timestamp_ivat_rdi=iVAT_without_distance_matrix_big_data(this_timestamp_vat_mst.cut);

no_of_time_stamps=5;

for time_stamp=2:no_of_time_stamps  

    time_stamp
	
	this_t_edges=table2array(readtable(['birthdeath.t0' time_stamp '.edges.csv']));
	fid = fopen(['birthdeath.t0' time_stamp '.comm'], 'r');
	cluster_id=0;
	node_cluster_labels=[];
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
    
	G = graph(this_t_edges(:,1),this_t_edges(:,2));
	distance_matrix=distances(G);

    a=[all_time_dataset_with_birth_death(no_of_data_points*(time_stamp-2)+1:no_of_data_points*(time_stamp-1),:) all_time_dataset_with_birth_death(no_of_data_points*(time_stamp-1)+1:no_of_data_points*time_stamp,:)];
    idx=(a(:,3)==Inf)&(a(:,8)~=Inf);
    
    added_datapoint_idx=a(idx,6);
    added_datapoints=a(idx,6:end);

    a(idx,:)=[];
    idx=(a(:,3)~=Inf)&(a(:,8)==Inf);
    deleted_datapoint_idx=a(idx,1);
    deleted_datapoints=a(idx,1:5);

    a(idx,:)=[];
    idx=(a(:,3)~=a(:,8))|(a(:,4)~=a(:,9));
    mutating_datapoint_idx=a(idx,1);
    mutating_datapoint_old=a(idx,1:5);
    mutating_datapoint_new=a(idx,6:end);

    idx=all_time_dataset_with_birth_death(:,2)==time_stamp;
    X=all_time_dataset_with_birth_death(idx,:);

    vat_mst_parts = this_timestamp_vat_mst.split_vat_mst_efficient(vertcat(mutating_datapoint_idx, deleted_datapoint_idx),Mdl);
    
    Mdl = KDTreeSearcher(X);
    [nn_idx,nn_K_dist] = knnsearch(Mdl,X,'K',K);

    [len,wid]=size(nn_idx);
    nn_idx_mapped=zeros(len,wid);
    for i=1:max(data_point_idx_mapping(:,1))
        idx=nn_idx==data_point_idx_mapping(i,1);
        nn_idx_mapped(idx)=data_point_idx_mapping(i,2);
    end


    for i=1:length(vat_mst_parts)
        for j=1:length(vat_mst_parts(i).data_points_idx)
            idx=data_point_idx_mapping(:,2)==vat_mst_parts(i).data_points_idx(j);
            vat_mst_parts(i).data_points(j,:)=X(idx,3:4);
            vat_mst_parts(i).nn_idx(j,:)=nn_idx_mapped(idx,:);
            vat_mst_parts(i).nn_K_dist(j,:)=nn_K_dist(idx,:);
        end
    end


    mutating_datapoint_idx_mapped=zeros(length(mutating_datapoint_idx),1);
    for i=1:length(mutating_datapoint_idx)
        idx=data_point_idx_mapping(:,2)==mutating_datapoint_idx(i);
        mutating_datapoint_idx_mapped(i)=data_point_idx_mapping(idx,1);
    end
    mutating_datapoint_new_dist_sorted_idx=nn_idx_mapped(mutating_datapoint_idx_mapped,:);
    mutating_datapoint_new_dist_sorted_idx=mutating_datapoint_new_dist_sorted_idx';
    mutating_datapoint_new_dist_sorted=nn_K_dist(mutating_datapoint_idx_mapped,:);
    mutating_datapoint_new_dist_sorted=mutating_datapoint_new_dist_sorted';

    added_datapoint_idx_mapped=zeros(length(added_datapoint_idx),1);
    for i=1:length(added_datapoint_idx)
        idx=data_point_idx_mapping(:,2)==added_datapoint_idx(i);
        added_datapoint_idx_mapped(i)=data_point_idx_mapping(idx,1);
    end
    added_datapoint_new_dist_sorted_idx=nn_idx_mapped(added_datapoint_idx_mapped,:);
    added_datapoint_new_dist_sorted_idx=added_datapoint_new_dist_sorted_idx';
    added_datapoint_new_dist_sorted=nn_K_dist(added_datapoint_idx_mapped,:);
    added_datapoint_new_dist_sorted=added_datapoint_new_dist_sorted';

    
    for i=1:length(mutating_datapoint_idx)
        vat_mst_parts(length(vat_mst_parts)+1) = VAT_MST(mutating_datapoint_idx(i),mutating_datapoint_new(i,3:4),1,1,0,mutating_datapoint_new_dist_sorted_idx(:,i)',mutating_datapoint_new_dist_sorted(:,i)');
    end

    for i=1:length(added_datapoint_idx)
        vat_mst_parts(length(vat_mst_parts)+1) = VAT_MST(added_datapoint_idx(i),added_datapoints(i,3:4),1,1,0,added_datapoint_new_dist_sorted_idx(:,i)',added_datapoint_new_dist_sorted(:,i)');
    end

    joint_mst=merge_mst_parts(vat_mst_parts,K,X(:,3:4),data_point_idx_mapping,nn_idx_mapped,nn_K_dist);
    
    
    this_timestamp_ivat_rdi=iVAT_without_distance_matrix_big_data(joint_mst.cut);

    this_timestamp_vat_mst=joint_mst;
       

end

