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

            scatter(this.data_points(:,1),this.data_points(:,2),80,node_color);
            % for i=1:n
            %     text(this.data_points(i,1),this.data_points(i,2),strcat('\leftarrow ',num2str(this.data_points_idx(i))));
            % end
            for i=2:n
                plot([this.data_points(this.I(i),1) this.data_points(this.I(this.C(i)),1)],[this.data_points(this.I(i),2) this.data_points(this.I(this.C(i)),2)],'k','LineWidth',2);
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

            idx=unique([find(ismember(this_mst_edges(:,1),datapoint_to_remove_idx));find(ismember(this_mst_edges(:,2),datapoint_to_remove_idx))]);

            removed_edges=this_mst_edges(idx,:);
            joining_points=unique(removed_edges);
            joining_points(ismember(joining_points,datapoint_to_remove_idx))=[];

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
            partitions_nn_idx = zeros(no_of_points,K,mst_partitions);
            partitions_nn_K_dist = zeros(no_of_points,K,mst_partitions);
            partitions_pointer=zeros(1,mst_partitions);

            for i=1:length(this_mst_edge_lengths)

                this_edge=this_mst_edges(i,:);
                this_edge_length=this_mst_edge_lengths(i);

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

                    partitions_I(1:2,this_edge_partition)=[1 2];%this_edge;
                    partitions_cut(1:2,this_edge_partition)=[0 this_edge_length];

                    partitions_pointer(this_edge_partition)=partitions_pointer(this_edge_partition)+2;

                else

                    data_point_idx_to_add=this_edge(1);

                    partitions_data_points_idx(partitions_pointer(this_edge_partition)+1,this_edge_partition)=data_point_idx_to_add;
                    partitions_connecting_data_points_idx(partitions_pointer(this_edge_partition)+1,this_edge_partition)=this_edge(2);

                    partitions_I(partitions_pointer(this_edge_partition)+1,this_edge_partition)=partitions_pointer(this_edge_partition)+1;%data_point_idx_to_add;
                    partitions_cut(partitions_pointer(this_edge_partition)+1,this_edge_partition)=this_edge_length;

                    partitions_pointer(this_edge_partition)=partitions_pointer(this_edge_partition)+1;

                end
            end

            all_included_data_points_idx=reshape(partitions_data_points_idx,1,[]);
            all_included_data_points_idx(all_included_data_points_idx==0)=[];
            idx=ismember(joining_points,all_included_data_points_idx);
            joining_points=joining_points(~idx);

            
            for i=1:length(joining_points)
                empty_partition=find(partitions_pointer==0);
                this_edge_partition=empty_partition(1);

                partitions_data_points_idx(1,this_edge_partition)=joining_points(i);
                partitions_connecting_data_points_idx(1,this_edge_partition)=joining_points(i);

                partitions_I(1,this_edge_partition)=1;%this_edge;
                partitions_cut(1,this_edge_partition)=0;

                partitions_pointer(this_edge_partition)=partitions_pointer(this_edge_partition)+1;
            end
            
            for i=1:mst_partitions
                
                [~,idx]=ismember(partitions_connecting_data_points_idx(1:partitions_pointer(i),i),partitions_data_points_idx(1:partitions_pointer(i),i));
                partitions_C(1:partitions_pointer(i),i)=idx;

                vat_mst_parts(i) = VAT_MST(partitions_data_points_idx(1:partitions_pointer(i),i),partitions_data_points(1:partitions_pointer(i),:,i),partitions_C(1:partitions_pointer(i),i),partitions_I(1:partitions_pointer(i),i),partitions_cut(1:partitions_pointer(i),i),zeros(partitions_pointer(i),K),zeros(partitions_pointer(i),K));
            end
        end

    end

end

