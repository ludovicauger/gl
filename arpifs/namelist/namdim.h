!  modifications
!  -------------
!     04/2005 C.Payan : addition of the integer key NUSE_ECCI
!              =0 : default value
!              =1 : YGOMEC*%ECCI array used (now by ECMWF only)
!     ------------------------------------------------------------------
NAMELIST/NAMDIM/&
  &NDGLG ,NDLON ,NDGUXG,NDLUXG,&
  &NFLEVG,NFAUX ,NTCMAX,NVARMAX,&
  &NMSMAX,NSMAX ,NSMIN ,NCMAX ,NXMAX ,NTMAX ,NPROMA,&
  &NPROMB,NPROMC,&
  &LCLDPIN,&
  &LGOMU    ,LGOMV    ,LGOMT    ,LGOMQ    ,&
  &LGOMO3   ,LGOMCLW  ,LGOMCIW  ,LGOMCC   ,&
  &LGSMU    ,LGSMV    ,LGSMT    ,LGSMQ    ,&
  &LGSMO3   ,LGSMCLW  ,LGSMCIW  ,LGSMCC   ,&
  &NUNDEFLD ,NUSE_ECCI
!     ------------------------------------------------------------------

