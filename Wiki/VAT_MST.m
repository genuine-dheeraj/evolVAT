classdef VAT_MST
    % A VAT MST class

    properties
        data_points_idx;
        data_points;
        C;
        I;
        cut;
        nn_idx;
        nn_K_dist;
    end

    methods
        function obj = VAT_MST(data_points_idx,data_points,C,I,cut,nn_idx,nn_K_dist)

            obj.data_points_idx = data_points_idx;
            obj.data_points = data_points;
            obj.C = C;
            obj.I = I;
            obj.cut = cut;
            obj.nn_idx = nn_idx;
            obj.nn_K_dist = nn_K_dist;
        end

        function visualize_vat_mst(this,node_color)
            [n,~]=size(this.data_points);

            scatter(this.data_points(:,1),this.data_points(:,2),30,node_color);
            % for i=1:n
            %     text(this.data_points(i,1),this.data_points(i,2),strcat('\leftarrow ',num2str(this.data_points_idx(i))));
            % end
            for i=2:n
                plot([this.data_points(this.I(i),1) this.data_points(this.I(this.C(i)),1)],[this.data_points(this.I(i),2) this.data_points(this.I(this.C(i)),2)],'k');
            end
        end

        function vat_mst_parts = split_vat_mst(this,datapoint_to_remove_idx,Mdl)

            [no_of_points,dim]=size(this.data_points);
            [~,K]=size(this.nn_idx);

            this_mst_edges=[this.data_points_idx(this.I);this.data_points_idx(this.I(this.C))]';
            this_mst_edge_lengths=this.cut;
            this_mst_edges(1,:)=[];
            this_mst_edge_lengths(1)=[];

            %this.data_points(datapoint_to_remove_idx,:)
            idx=unique([find(this_mst_edges(:,1)==datapoint_to_remove_idx);find(this_mst_edges(:,2)==datapoint_to_remove_idx)]);

            removed_edges=this_mst_edges(idx,:);
            joining_points=reshape(removed_edges,1,[]);
            joining_points(joining_points==datapoint_to_remove_idx)=[];

            this_mst_edges(idx,:)=[];
            this_mst_edge_lengths(idx)=[];

            mst_partitions=length(idx);

            partitions_data_points_idx = zeros(no_of_points,mst_partitions);
            partitions_data_points = zeros(no_of_points,dim,mst_partitions);
            partitions_C = zeros(no_of_points,mst_partitions);
            partitions_I = zeros(no_of_points,mst_partitions);
            partitions_cut = zeros(no_of_points,mst_partitions);
            % partitions_nn_idx = zeros(no_of_points,K,mst_partitions);
            % partitions_nn_K_dist = zeros(no_of_points,K,mst_partitions);
            partitions_pointer=zeros(1,mst_partitions);

            for i=1:length(this_mst_edge_lengths)


                this_edge=this_mst_edges(i,:);
                this_edge_length=this_mst_edge_lengths(i);

                Lia=ismember(joining_points,this_edge);
                if(any(Lia))
                    joining_points=joining_points(~Lia);
                end

                % this_edge_partition=[];
                % for j=1:mst_partitions
                %     if(sum(partitions_data_points_idx(1:partitions_pointer(j),j)==this_edge(1)) + sum(partitions_data_points_idx(1:partitions_pointer(j),j)==this_edge(2)) > 0)
                %         this_edge_partition=j;
                %         break;
                %     end
                % end

                this_edge_partition_tmp_1=partitions_data_points_idx==this_edge(1);
                this_edge_partition_tmp_2=partitions_data_points_idx==this_edge(2);
                this_edge_partition_tmp=any(this_edge_partition_tmp_1 | this_edge_partition_tmp_2);
                this_edge_partition=find(this_edge_partition_tmp);


                % if(this_edge_partition~=this_edge_partition_1)
                %     1
                % end

                if(isempty(this_edge_partition))
                    empty_partition=find(partitions_pointer==0);
                    this_edge_partition=empty_partition(1);

                    partitions_data_points_idx(1,this_edge_partition)=this_edge(1);
                    partitions_data_points_idx(2,this_edge_partition)=this_edge(2);

                    partitions_data_points(1,:,this_edge_partition)=this.data_points(this.data_points_idx==this_edge(1),:);
                    partitions_data_points(2,:,this_edge_partition)=this.data_points(this.data_points_idx==this_edge(2),:);

                    partitions_C(1:2,this_edge_partition)=[1 1];
                    partitions_I(1:2,this_edge_partition)=[1 2];%this_edge;
                    partitions_cut(1:2,this_edge_partition)=[0 this_edge_length];


                    a=this.data_points_idx==this_edge(1);
                    tmp=this.nn_idx(a,:);
                    tmp1=this.nn_K_dist(a,:);
                    id_to_remove=tmp==datapoint_to_remove_idx;
                    if(sum(id_to_remove)>0)
                        [tmp,tmp1] = knnsearch(Mdl,this.data_points(a,:),'K',K+1);
                        idx_to_remove=find(id_to_remove);
                        tmp(idx_to_remove)=[];
                        tmp1(idx_to_remove)=[];

                        partitions_nn_idx(1,:,this_edge_partition)=tmp;
                        partitions_nn_K_dist(1,:,this_edge_partition)=tmp1;
                    else
                        partitions_nn_idx(1,:,this_edge_partition)=tmp;
                        partitions_nn_K_dist(1,:,this_edge_partition)=tmp1;
                    end

                    a=this.data_points_idx==this_edge(2);
                    tmp=this.nn_idx(a,:);
                    tmp1=this.nn_K_dist(a,:);
                    id_to_remove=tmp==datapoint_to_remove_idx;
                    if(sum(id_to_remove)>0)
                        [tmp,tmp1] = knnsearch(Mdl,this.data_points(a,:),'K',K+1);
                        idx_to_remove=find(id_to_remove);
                        tmp(idx_to_remove)=[];
                        tmp1(idx_to_remove)=[];

                        partitions_nn_idx(2,:,this_edge_partition)=tmp;
                        partitions_nn_K_dist(2,:,this_edge_partition)=tmp1;
                    else
                        partitions_nn_idx(2,:,this_edge_partition)=tmp;
                        partitions_nn_K_dist(2,:,this_edge_partition)=tmp1;
                    end

                    partitions_pointer(this_edge_partition)=partitions_pointer(this_edge_partition)+2;

                else
                    % tmp=find(partitions_data_points_idx(1:partitions_pointer(this_edge_partition),this_edge_partition)==this_edge(1));
                    % data_point_idx_to_add=this_edge(2);
                    % if(isempty(tmp))
                    %     tmp=find(partitions_data_points_idx(1:partitions_pointer(this_edge_partition),this_edge_partition)==this_edge(2));
                    %     data_point_idx_to_add=this_edge(1);
                    % end

                    if any(any(this_edge_partition_tmp_1))
                        data_point_idx_to_add=this_edge(2);
                        tmp=mod(find(this_edge_partition_tmp_1),no_of_points);
                    else
                        data_point_idx_to_add=this_edge(1);
                        tmp=mod(find(this_edge_partition_tmp_2),no_of_points);
                    end

                    % if(data_point_idx_to_add~=data_point_idx_to_add_1)
                    %     error=1
                    % end
                    % if(tmp~=tmp_1)
                    %     error=1
                    % end


                    partitions_data_points_idx(partitions_pointer(this_edge_partition)+1,this_edge_partition)=data_point_idx_to_add;
                    partitions_data_points(partitions_pointer(this_edge_partition)+1,:,this_edge_partition)=this.data_points(this.data_points_idx==data_point_idx_to_add,:);
                    partitions_C(partitions_pointer(this_edge_partition)+1,this_edge_partition)=tmp;
                    partitions_I(partitions_pointer(this_edge_partition)+1,this_edge_partition)=partitions_pointer(this_edge_partition)+1;%data_point_idx_to_add;
                    partitions_cut(partitions_pointer(this_edge_partition)+1,this_edge_partition)=this_edge_length;

                    a=this.data_points_idx==data_point_idx_to_add;
                    tmp=this.nn_idx(a,:);
                    tmp1=this.nn_K_dist(a,:);
                    id_to_remove=tmp==datapoint_to_remove_idx;
                    if(sum(id_to_remove)>0)
                        [tmp,tmp1] = knnsearch(Mdl,this.data_points(a,:),'K',K+1);
                        idx_to_remove=find(id_to_remove);
                        tmp(idx_to_remove)=[];
                        tmp1(idx_to_remove)=[];

                        partitions_nn_idx(partitions_pointer(this_edge_partition)+1,:,this_edge_partition)=tmp;
                        partitions_nn_K_dist(partitions_pointer(this_edge_partition)+1,:,this_edge_partition)=tmp1;
                    else
                        partitions_nn_idx(partitions_pointer(this_edge_partition)+1,:,this_edge_partition)=tmp;
                        partitions_nn_K_dist(partitions_pointer(this_edge_partition)+1,:,this_edge_partition)=tmp1;
                    end

                    partitions_pointer(this_edge_partition)=partitions_pointer(this_edge_partition)+1;

                end
            end

            for i=1:length(joining_points)
                empty_partition=find(partitions_pointer==0);
                this_edge_partition=empty_partition(1);

                partitions_data_points_idx(1,this_edge_partition)=joining_points(i);

                partitions_data_points(1,:,this_edge_partition)=this.data_points(this.data_points_idx==joining_points(i),:);

                partitions_C(1,this_edge_partition)=1;
                partitions_I(1,this_edge_partition)=1;%this_edge;
                partitions_cut(1,this_edge_partition)=0;

                a=this.data_points_idx==joining_points(i);
                tmp=this.nn_idx(a,:);
                tmp1=this.nn_K_dist(a,:);
                id_to_remove=tmp==datapoint_to_remove_idx;
                if(sum(id_to_remove)>0)
                    [tmp,tmp1] = knnsearch(Mdl,this.data_points(a,:),'K',K+1);
                    idx_to_remove=find(id_to_remove);
                    tmp(idx_to_remove)=[];
                    tmp1(idx_to_remove)=[];

                    partitions_nn_idx(1,:,this_edge_partition)=tmp;
                    partitions_nn_K_dist(1,:,this_edge_partition)=tmp1;
                else
                    partitions_nn_idx(1,:,this_edge_partition)=tmp;
                    partitions_nn_K_dist(1,:,this_edge_partition)=tmp1;
                end

                partitions_pointer(this_edge_partition)=partitions_pointer(this_edge_partition)+1;
            end

            for i=1:mst_partitions
                vat_mst_parts(i) = VAT_MST(partitions_data_points_idx(1:partitions_pointer(i),i),partitions_data_points(1:partitions_pointer(i),:,i),partitions_C(1:partitions_pointer(i),i),partitions_I(1:partitions_pointer(i),i),partitions_cut(1:partitions_pointer(i),i),partitions_nn_idx(1:partitions_pointer(i),:,i),partitions_nn_K_dist(1:partitions_pointer(i),:,i));
            end
        end

        function vat_mst_parts = split_vat_mst_efficient(this,datapoint_to_remove_idx,Mdl)

            [no_of_points,dim]=size(this.data_points);
            [~,K]=size(this.nn_idx);
            no_of_datapoint_to_remove=length(datapoint_to_remove_idx);

            this_mst_nodes=this.data_points_idx;
            for i=1:no_of_datapoint_to_remove
                this_mst_nodes(this_mst_nodes==datapoint_to_remove_idx(i))=[];
            end

            this_mst_edges=[this.data_points_idx(this.I) this.data_points_idx(this.I(this.C))];
            this_mst_edge_lengths=this.cut;
            this_mst_edges(1,:)=[];
            this_mst_edge_lengths(1)=[];

            %idx=unique([find(this_mst_edges(:,1)==datapoint_to_remove_idx);find(this_mst_edges(:,2)==datapoint_to_remove_idx)]);
            idx=unique([find(ismember(this_mst_edges(:,1),datapoint_to_remove_idx));find(ismember(this_mst_edges(:,2),datapoint_to_remove_idx))]);

            removed_edges=this_mst_edges(idx,:);
            %joining_points=reshape(removed_edges,1,[]);
            joining_points=unique(removed_edges);
            joining_points(ismember(joining_points,datapoint_to_remove_idx))=[];

            % joining_points_1=joining_points;

            this_mst_edges(idx,:)=[];
            this_mst_edge_lengths(idx)=[];

            no_of_edges=length(this_mst_edge_lengths);

            [a1,b1]=sort(this_mst_edges(:,2));
            c1=a1(2:end)-a1(1:end-1);
            d1=find(c1~=0);
            edge_start_end_idx=[[a1(d1);a1(end)] [1;d1+1] [d1;no_of_edges]];

            node_connectivity_matrix=zeros(max(this_mst_nodes),100);
            each_node_connecting_node=zeros(length(this_mst_nodes),1);
            for i=1:length(edge_start_end_idx)
                a=this_mst_edges(b1(edge_start_end_idx(i,2):edge_start_end_idx(i,3)),:);
                a=a(:,1);
                node_connectivity_matrix(edge_start_end_idx(i,1),1:length(a))=a';
                each_node_connecting_node(a)=edge_start_end_idx(i,1);
            end


            each_node_partition_idx=zeros(max(this_mst_nodes),1);


            mst_partitions=length(idx);

            partitions_data_points_idx = zeros(no_of_points,mst_partitions);
            partitions_connecting_data_points_idx = zeros(no_of_points,mst_partitions);

            partitions_data_points = zeros(no_of_points,dim,mst_partitions);
            partitions_C = zeros(no_of_points,mst_partitions);
            partitions_I = zeros(no_of_points,mst_partitions);
            partitions_cut = zeros(no_of_points,mst_partitions);
            % partitions_nn_idx = zeros(no_of_points,K,mst_partitions);
            % partitions_nn_K_dist = zeros(no_of_points,K,mst_partitions);
            partitions_pointer=zeros(1,mst_partitions);

            for i=1:length(this_mst_edge_lengths)

                this_edge=this_mst_edges(i,:);
                this_edge_length=this_mst_edge_lengths(i);

                % Lia=ismember(joining_points,this_edge);
                % if(any(Lia))
                %     joining_points=joining_points(~Lia);
                % end

                if(each_node_partition_idx(this_edge(1))~=0)
                    this_edge_partition=each_node_partition_idx(this_edge(1));
                else
                    this_edge_partition=each_node_partition_idx(this_edge(2));
                end
                a=node_connectivity_matrix(this_edge(1),:);
                a(a==0)=[];
                each_node_partition_idx(a)=this_edge_partition;

                a=node_connectivity_matrix(this_edge(2),:);
                a(a==0)=[];
                each_node_partition_idx(a)=this_edge_partition;


                if(this_edge_partition==0)
                    empty_partition=find(partitions_pointer==0);
                    this_edge_partition=empty_partition(1);

                    this_edge_partition_1=empty_partition(1);
                    a=node_connectivity_matrix(this_edge(1),:);
                    a(a==0)=[];
                    each_node_partition_idx(a)=this_edge_partition_1;

                    a=node_connectivity_matrix(this_edge(2),:);
                    a(a==0)=[];
                    each_node_partition_idx(a)=this_edge_partition_1;


                    partitions_data_points_idx(1,this_edge_partition)=this_edge(1);
                    partitions_data_points_idx(2,this_edge_partition)=this_edge(2);

                    partitions_connecting_data_points_idx(1,this_edge_partition)=this_edge(1);
                    partitions_connecting_data_points_idx(2,this_edge_partition)=this_edge(1);

                    % partitions_data_points(1,:,this_edge_partition)=this.data_points(this.data_points_idx==this_edge(1),:);
                    % partitions_data_points(2,:,this_edge_partition)=this.data_points(this.data_points_idx==this_edge(2),:);

                    %partitions_C(1:2,this_edge_partition)=[1 1];
                    partitions_I(1:2,this_edge_partition)=[1 2];%this_edge;
                    partitions_cut(1:2,this_edge_partition)=[0 this_edge_length];


                    % a=this.data_points_idx==this_edge(1);
                    % tmp=this.nn_idx(a,:);
                    % tmp1=this.nn_K_dist(a,:);
                    % id_to_remove=tmp==datapoint_to_remove_idx;
                    % if(sum(id_to_remove)>0)
                    %     [tmp,tmp1] = knnsearch(Mdl,this.data_points(a,:),'K',K+1);
                    %     idx_to_remove=find(id_to_remove);
                    %     tmp(idx_to_remove)=[];
                    %     tmp1(idx_to_remove)=[];
                    %
                    %     partitions_nn_idx(1,:,this_edge_partition)=tmp;
                    %     partitions_nn_K_dist(1,:,this_edge_partition)=tmp1;
                    % else
                    %     partitions_nn_idx(1,:,this_edge_partition)=tmp;
                    %     partitions_nn_K_dist(1,:,this_edge_partition)=tmp1;
                    % end

                    % a=this.data_points_idx==this_edge(2);
                    % tmp=this.nn_idx(a,:);
                    % tmp1=this.nn_K_dist(a,:);
                    % id_to_remove=tmp==datapoint_to_remove_idx;
                    % if(sum(id_to_remove)>0)
                    %     [tmp,tmp1] = knnsearch(Mdl,this.data_points(a,:),'K',K+1);
                    %     idx_to_remove=find(id_to_remove);
                    %     tmp(idx_to_remove)=[];
                    %     tmp1(idx_to_remove)=[];
                    %
                    %     partitions_nn_idx(2,:,this_edge_partition)=tmp;
                    %     partitions_nn_K_dist(2,:,this_edge_partition)=tmp1;
                    % else
                    %     partitions_nn_idx(2,:,this_edge_partition)=tmp;
                    %     partitions_nn_K_dist(2,:,this_edge_partition)=tmp1;
                    % end

                    partitions_pointer(this_edge_partition)=partitions_pointer(this_edge_partition)+2;

                else

                    data_point_idx_to_add=this_edge(1);
                    %tmp=find(partitions_data_points_idx(:,this_edge_partition)==this_edge(2));

                    partitions_data_points_idx(partitions_pointer(this_edge_partition)+1,this_edge_partition)=data_point_idx_to_add;
                    partitions_connecting_data_points_idx(partitions_pointer(this_edge_partition)+1,this_edge_partition)=this_edge(2);

                    %partitions_data_points(partitions_pointer(this_edge_partition)+1,:,this_edge_partition)=this.data_points(this.data_points_idx==data_point_idx_to_add,:);
                    %partitions_C(partitions_pointer(this_edge_partition)+1,this_edge_partition)=tmp;
                    partitions_I(partitions_pointer(this_edge_partition)+1,this_edge_partition)=partitions_pointer(this_edge_partition)+1;%data_point_idx_to_add;
                    partitions_cut(partitions_pointer(this_edge_partition)+1,this_edge_partition)=this_edge_length;

                    % a=this.data_points_idx==data_point_idx_to_add;
                    % tmp=this.nn_idx(a,:);
                    % tmp1=this.nn_K_dist(a,:);
                    % id_to_remove=tmp==datapoint_to_remove_idx;
                    % if(sum(id_to_remove)>0)
                    %     [tmp,tmp1] = knnsearch(Mdl,this.data_points(a,:),'K',K+1);
                    %     idx_to_remove=find(id_to_remove);
                    %     tmp(idx_to_remove)=[];
                    %     tmp1(idx_to_remove)=[];
                    %
                    %     partitions_nn_idx(partitions_pointer(this_edge_partition)+1,:,this_edge_partition)=tmp;
                    %     partitions_nn_K_dist(partitions_pointer(this_edge_partition)+1,:,this_edge_partition)=tmp1;
                    % else
                    %     partitions_nn_idx(partitions_pointer(this_edge_partition)+1,:,this_edge_partition)=tmp;
                    %     partitions_nn_K_dist(partitions_pointer(this_edge_partition)+1,:,this_edge_partition)=tmp1;
                    % end

                    partitions_pointer(this_edge_partition)=partitions_pointer(this_edge_partition)+1;

                end
            end

            all_included_data_points_idx=reshape(partitions_data_points_idx,1,[]);
            all_included_data_points_idx(all_included_data_points_idx==0)=[];
            idx=ismember(joining_points,all_included_data_points_idx);
            joining_points=joining_points(~idx);

            % if(joining_points~=joining_points_1)
            %     error1=1
            % end

            for i=1:length(joining_points)
                empty_partition=find(partitions_pointer==0);
                this_edge_partition=empty_partition(1);

                partitions_data_points_idx(1,this_edge_partition)=joining_points(i);
                partitions_connecting_data_points_idx(1,this_edge_partition)=joining_points(i);

                %partitions_data_points(1,:,this_edge_partition)=this.data_points(this.data_points_idx==joining_points(i),:);
                %partitions_C(1,this_edge_partition)=1;
                partitions_I(1,this_edge_partition)=1;%this_edge;
                partitions_cut(1,this_edge_partition)=0;

                % a=this.data_points_idx==joining_points(i);
                % tmp=this.nn_idx(a,:);
                % tmp1=this.nn_K_dist(a,:);
                % id_to_remove=tmp==datapoint_to_remove_idx;
                % if(sum(id_to_remove)>0)
                %     [tmp,tmp1] = knnsearch(Mdl,this.data_points(a,:),'K',K+1);
                %     idx_to_remove=find(id_to_remove);
                %     tmp(idx_to_remove)=[];
                %     tmp1(idx_to_remove)=[];
                %
                %     partitions_nn_idx(1,:,this_edge_partition)=tmp;
                %     partitions_nn_K_dist(1,:,this_edge_partition)=tmp1;
                % else
                %     partitions_nn_idx(1,:,this_edge_partition)=tmp;
                %     partitions_nn_K_dist(1,:,this_edge_partition)=tmp1;
                % end

                partitions_pointer(this_edge_partition)=partitions_pointer(this_edge_partition)+1;
            end

            % for i=1:mst_partitions
            %     [~,idx]=ismember(partitions_data_points_idx(1:partitions_pointer(i),i),this.data_points_idx);
            %     partitions_data_points(1:partitions_pointer(i),:,i)=this.data_points(idx,:);
            %     partitions_nn_idx(1:partitions_pointer(i),:,i)=this.nn_idx(idx,:);
            %     partitions_nn_K_dist(1:partitions_pointer(i),:,i)=this.nn_K_dist(idx,:);
            % 
            %     idx=find(ismember(partitions_nn_idx,datapoint_to_remove_idx));
            %     [a,b,~]=ind2sub(size(partitions_nn_idx),idx);
            % 
            %     [tmp,tmp1] = knnsearch(Mdl,partitions_data_points(a,:,i),'K',K+no_of_datapoint_to_remove);
            %     for j=1:length(a)
            %         partitions_nn_idx_tmp=tmp(j,:);
            %         partitions_nn_K_dist_tmp=tmp1(j,:);
            % 
            %         idx=ismember(partitions_nn_idx_tmp,datapoint_to_remove_idx);
            %         partitions_nn_idx_tmp(idx)=[];
            %         partitions_nn_K_dist_tmp(idx)=[];
            % 
            %         % tmp_updated=partitions_nn_idx_tmp(1:K);
            %         % tmp1_updated=partitions_nn_K_dist_tmp(1:K);
            % 
            %         partitions_nn_idx(a(j),:,i)=partitions_nn_idx_tmp(1:K);
            %         partitions_nn_K_dist(a(j),:,i)=partitions_nn_K_dist_tmp(1:K);
            %     end
            %     % 
            %     % for j=1:length(a)
            %     %     tmp_tmp=tmp(j,:);
            %     %     tmp_tmp(b(j))=[];
            %     %     tmp_updated(j,:)=tmp_tmp(1:K);
            %     % 
            %     %     tmp_tmp=tmp1(j,:);
            %     %     tmp_tmp(b(j))=[];
            %     %     tmp1_updated(j,:)=tmp_tmp(1:K);
            %     % end
            %     % partitions_nn_idx(a,:,i)=tmp_updated;
            %     % partitions_nn_K_dist(a,:,i)=tmp1_updated;
            % 
            %     [~,idx]=ismember(partitions_connecting_data_points_idx(1:partitions_pointer(i),i),partitions_data_points_idx(1:partitions_pointer(i),i));
            %     partitions_C(1:partitions_pointer(i),i)=idx;
            % 
            %     vat_mst_parts(i) = VAT_MST(partitions_data_points_idx(1:partitions_pointer(i),i),partitions_data_points(1:partitions_pointer(i),:,i),partitions_C(1:partitions_pointer(i),i),partitions_I(1:partitions_pointer(i),i),partitions_cut(1:partitions_pointer(i),i),partitions_nn_idx(1:partitions_pointer(i),:,i),partitions_nn_K_dist(1:partitions_pointer(i),:,i));
            % end
            for i=1:mst_partitions
                
                [~,idx]=ismember(partitions_connecting_data_points_idx(1:partitions_pointer(i),i),partitions_data_points_idx(1:partitions_pointer(i),i));
                partitions_C(1:partitions_pointer(i),i)=idx;

                vat_mst_parts(i) = VAT_MST(partitions_data_points_idx(1:partitions_pointer(i),i),partitions_data_points(1:partitions_pointer(i),:,i),partitions_C(1:partitions_pointer(i),i),partitions_I(1:partitions_pointer(i),i),partitions_cut(1:partitions_pointer(i),i),zeros(partitions_pointer(i),K),zeros(partitions_pointer(i),K));
            end
        end

    end

end

