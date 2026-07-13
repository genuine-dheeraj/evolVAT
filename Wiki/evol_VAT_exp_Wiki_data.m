clc;
clear all;
close all;

load('time_evolving_embedding.mat');

no_of_time_stamps=31;
all_time_cluster_start_end=cell(1,no_of_time_stamps);

no_of_addition_update_delete_unchanged=zeros(no_of_time_stamps,4);

evolving_features=time_evolving_embedding;
[no_of_users,wid]=size(evolving_features);
evolving_features_per_day=wid/no_of_time_stamps;

all_time_dataset_evolving_features=zeros(no_of_users*no_of_time_stamps,evolving_features_per_day+2);
for i=1:no_of_users
    this_user_data=evolving_features(i,:);
    this_user_data1=reshape(this_user_data,evolving_features_per_day,[])';

    a=sum(~isnan(this_user_data1),2);
    this_user_data_time_stamps=find(a>0);

    if(length(this_user_data_time_stamps)>1)
        for j=2:length(this_user_data_time_stamps)
            this_user_data1(this_user_data_time_stamps(j-1)+1:this_user_data_time_stamps(j)-1,:)=repmat(this_user_data1(this_user_data_time_stamps(j-1),:),this_user_data_time_stamps(j)-this_user_data_time_stamps(j-1)-1,1);
        end
    end

    all_time_dataset_evolving_features((i-1)*no_of_time_stamps+1:i*no_of_time_stamps,:)=[repmat(i,no_of_time_stamps,1) [1:no_of_time_stamps]' this_user_data1];
end

all_time_dataset_evolving_features_normalized=all_time_dataset_evolving_features;
for i=3:evolving_features_per_day+2
    tmp=all_time_dataset_evolving_features(:,i);
    idx=~isnan(tmp);
    a=rescale(tmp(idx));
    all_time_dataset_evolving_features_normalized(idx,i)=a;
end

all_time_dataset=all_time_dataset_evolving_features_normalized;


no_of_data_points=max(all_time_dataset(:,1));

a=sum(isnan(all_time_dataset(:,3:end)),2);
idx=a==evolving_features_per_day;
all_time_dataset(idx,3:end)=Inf;
all_time_dataset(isnan(all_time_dataset))=0;

[len,wid]=size(all_time_dataset);


all_timestamp_vat_mst=[];
all_step_time=[];

%Parameters
K=20;

% t=1 (first time stamp)
idx=all_time_dataset(:,2)==1;
X=all_time_dataset(idx,:);

data_point_idx_mapping=1:length(X);
idx=X(:,3)==Inf;
data_point_idx_mapping(idx)=[];
data_point_idx_mapping=[1:length(data_point_idx_mapping);data_point_idx_mapping]';

X(idx,:)=[];

[len,~]=size(X);
no_of_addition_update_delete_unchanged(1,1)=len;

% Create K-D Tree
tic
Mdl = KDTreeSearcher(X(:,3:end));
[nn_idx,nn_K_dist] = knnsearch(Mdl,X(:,3:end),'K',K);
kdtree_create_time=toc;

% Create MST
tic
this_timestamp_vat_mst=create_mst(data_point_idx_mapping(:,1),X(:,3:end),nn_idx,nn_K_dist,K);
mst_create_time=toc;

this_timestamp_vat_mst.data_points_idx=data_point_idx_mapping(:,2);

[len,wid]=size(this_timestamp_vat_mst.nn_idx);
this_timestamp_vat_mst_nn_idx_mapped=zeros(len,wid);
for i=1:max(data_point_idx_mapping(:,1))
    idx=this_timestamp_vat_mst.nn_idx==data_point_idx_mapping(i,1);
    this_timestamp_vat_mst_nn_idx_mapped(idx)=data_point_idx_mapping(i,2);
end
this_timestamp_vat_mst.nn_idx=this_timestamp_vat_mst_nn_idx_mapped;

this_timestamp_ivat_rdi=iVAT_without_distance_matrix_big_data(this_timestamp_vat_mst.cut);

figure;
hold all;
imagesc(this_timestamp_ivat_rdi);colormap gray; axis off; axis equal;

all_timestamp_vat_mst=[all_timestamp_vat_mst this_timestamp_vat_mst];

for time_stamp=2:no_of_time_stamps-1

    idx=all_time_dataset(:,2)==time_stamp-1;
    previous_time_dataset=all_time_dataset(idx,:);

    idx=all_time_dataset(:,2)==time_stamp;
    this_time_dataset=all_time_dataset(idx,:);
    
    idx=((previous_time_dataset(:,3)==Inf)&(this_time_dataset(:,3)~=Inf));
    added_datapoint_idx=this_time_dataset(idx,1);
    added_datapoints=this_time_dataset(idx,3:end);

    
    idx=((previous_time_dataset(:,3)~=Inf)&(this_time_dataset(:,3)==Inf));
    deleted_datapoint_idx=this_time_dataset(idx,1);
    deleted_datapoints=previous_time_dataset(idx,3:end);

    
    idx=((previous_time_dataset(:,3)~=this_time_dataset(:,3))&(previous_time_dataset(:,3)~=Inf)&(this_time_dataset(:,3)~=Inf));
    for i=2:evolving_features_per_day
        idx=idx|((previous_time_dataset(:,2+i)~=this_time_dataset(:,2+i))&(previous_time_dataset(:,2+i)~=Inf)&(this_time_dataset(:,2+i)~=Inf));
    end
    mutating_datapoint_idx=this_time_dataset(idx,1);
    mutating_datapoint_old=previous_time_dataset(idx,3:end);
    mutating_datapoint_new=this_time_dataset(idx,3:end);


    idx=all_time_dataset(:,2)==time_stamp;
    X=all_time_dataset(idx,:);

    data_point_idx_mapping=1:length(X);
    idx=X(:,3)==Inf;
    data_point_idx_mapping(idx)=[];
    data_point_idx_mapping=[1:length(data_point_idx_mapping);data_point_idx_mapping]';

    X(idx,:)=[];
    
    all_datapoints_idx_till_previous_time=find(sum(~isnan(evolving_features(:,1:(time_stamp-1)*evolving_features_per_day)),2)>0);
    all_datapoints_idx_till_this_time=find(sum(~isnan(evolving_features(:,1:time_stamp*evolving_features_per_day)),2)>0);
    common_datapoint_idx_previous_this=intersect(all_datapoints_idx_till_previous_time,all_datapoints_idx_till_this_time);

    no_of_addition_update_delete_unchanged(time_stamp,1)=length(added_datapoint_idx);
    no_of_addition_update_delete_unchanged(time_stamp,2)=length(mutating_datapoint_idx);
    no_of_addition_update_delete_unchanged(time_stamp,3)=length(deleted_datapoint_idx);
    no_of_addition_update_delete_unchanged(time_stamp,4)=len-length(added_datapoint_idx)-length(mutating_datapoint_idx);
    
    
    vat_mst_parts = this_timestamp_vat_mst.split_vat_mst_efficient(vertcat(mutating_datapoint_idx, deleted_datapoint_idx),Mdl);
    
    Mdl = KDTreeSearcher(X(:,3:end));
    [nn_idx,nn_K_dist] = knnsearch(Mdl,X(:,3:end),'K',K);

    [len,wid]=size(nn_idx);
    nn_idx_mapped=zeros(len,wid);
    for i=1:max(data_point_idx_mapping(:,1))
        idx=nn_idx==data_point_idx_mapping(i,1);
        nn_idx_mapped(idx)=data_point_idx_mapping(i,2);
    end


    for i=1:length(vat_mst_parts)
        for j=1:length(vat_mst_parts(i).data_points_idx)
            idx=data_point_idx_mapping(:,2)==vat_mst_parts(i).data_points_idx(j);
            vat_mst_parts(i).data_points(j,:)=X(idx,3:end);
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
        vat_mst_parts(length(vat_mst_parts)+1) = VAT_MST(mutating_datapoint_idx(i),mutating_datapoint_new(i,:),1,1,0,mutating_datapoint_new_dist_sorted_idx(:,i)',mutating_datapoint_new_dist_sorted(:,i)');
    end

    for i=1:length(added_datapoint_idx)
        vat_mst_parts(length(vat_mst_parts)+1) = VAT_MST(added_datapoint_idx(i),added_datapoints(i,:),1,1,0,added_datapoint_new_dist_sorted_idx(:,i)',added_datapoint_new_dist_sorted(:,i)');
    end

    joint_mst=merge_mst_parts(vat_mst_parts,K,X(:,3:end),data_point_idx_mapping,nn_idx_mapped,nn_K_dist);
    
    this_timestamp_ivat_rdi=iVAT_without_distance_matrix_big_data(joint_mst.cut);
    
    this_timestamp_vat_mst=joint_mst;

    figure;
    hold all;
    imagesc(this_timestamp_ivat_rdi);colormap gray; axis off; axis equal;
    
end


