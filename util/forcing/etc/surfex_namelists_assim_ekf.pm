%assim=(
 NAM_ASSIM=>{
   CASSIM_ISBA       => '"EKF",',
 },
 NAM_DIAG_ISBAn=>{
   LSURF_MISC_BUDGET => '.TRUE.,',
 },
 NAM_IO_VARASSIM=>{
   LPRT              =>  'LPRT',
   LSIM              =>  'LSIM',
   LBEV              =>  'LBEV',
   LBFIXED           =>  'LBFIXED',
 },
 NAM_OBS=>{
   NOBSTYPE          => '2,',
   YERROBS           => '1.0,0.1,0.4,',
   INCO              => 'INCO',
 },
 NAM_VAR=>{
   IVAR              => 'VV,',
   NVAR              => 'NV,',
   XVAR_M            => '"WG2","WG1","TG2","TG1",',
   XSIGMA_M          => '0.15,0.1,2.0,2.0,',
   TPRT_M            => '0.0001,0.0001,0.00001,0.00001,',
   INCV              => 'INCV',
   SCALE_Q           => '0.125,',
 },
);
