function created_mst=create_mst(data_points_idx,data_points,nn_idx,nn_K_dist,K)

[C_kdt,I_kdt,cut_kdt]=kDTVAT(data_points,K,nn_idx,nn_K_dist);
I_kdt=I_kdt(data_points_idx);

created_mst = VAT_MST(data_points_idx,data_points,C_kdt,I_kdt,cut_kdt,nn_idx,nn_K_dist);

end