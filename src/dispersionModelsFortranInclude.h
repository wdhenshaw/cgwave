       integer dispersionModel
       integer noDispersion,drude,gdm
       parameter( noDispersion=0, drude=1, gdm=2 )

       integer getDispersiveBoundaryForcing
       real alphaP

       real sr,si
       integer numberOfPolarizationVectors,maxNumberOfPolarizationVectors
       parameter( maxNumberOfPolarizationVectors=50 )
       real chir(0:maxNumberOfPolarizationVectors-1), chii(0:maxNumberOfPolarizationVectors-1)  

       integer iv
       real ubv, pbv(0:maxNumberOfPolarizationVectors-1) 
       real amp,cost,sint,expt, cosxi, sinxi
