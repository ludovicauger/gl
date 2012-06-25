!     Set up aerosols optical parameters for a climatological profile   
Subroutine rttov_opdpscattir_ad( &
      & nchannels   , &! in
      & nprofiles   , &! in
      & nlevels     , &! in
      & channels    , &! in
      & lprofiles   , &! in
      & aux         , &! in
      & aux_ad      , &! inout
      & profiles    , &! in
      & profiles_ad , &
      & coef        , &
      & coef_scatt_ir,&
      & raytracing  , &
      & raytracing_ad,&
      & transmission_scatt_ir,&
      & transmission_scatt_ir_ad,&
      & transmission_scatt_ir_stream,&
      & transmission_scatt_ir_stream_ad,&
      & optp        , &
      & ircld,        &
      & ircld_ad,     &
      & addaerosl,    &
      & addclouds) 

!     Description:
!     To set up profile-dependent variables for subsequent
!     rt calculations by other subroutines of RTIASI.
!
!     Method:
!
!     Owner:
!     EUMETSAT
!
!     History:
!     Version      Date        Comment
!     1           01/6/2004    Marco Matricardi. ECMWF.
!     1.1         05/02/2007   Removed polarisation index R Saunders
!     1.2         11/10/2007   iaernum & iaertyp in profile_aux
!
!     Code description:
!       Language:              Fortran 90.
!       Software Standards:    "European Standards for Writing and Documenting
!                              Exchangeable Fortran 90 code".
!
!     Module used:


      Use rttov_types, Only :   &
!     Imported Type Definitions:
      & rttov_coef           ,   &
      & profile_Type         ,   &
      & raytracing_type      ,   &
      & transmission_scatt_ir_type       ,   &
      & rttov_coef_scatt_ir  ,   &
      & rttov_optpar_ir      ,   &
      & profile_aux          ,   &
      & ircld_type 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

      Use parkind1   , Only :   &
!     Imported parameters:
     & jpim,jprb 

      Use rttov_const, Only :   &
!     Imported parameters:
     & pi,deg2rad,jpazn,e00,t00,ti 




USE PARKIND1  ,ONLY : JPRB
      implicit none

!       Scalar arguments with intent in:
      logical, intent(in) :: addclouds
      logical, intent(in) :: addaerosl
      integer(kind=jpim), intent(in) :: nprofiles
      integer(kind=jpim), intent(in) :: nchannels
      integer(kind=jpim), intent(in) :: nlevels
      integer(kind=jpim), intent(in) :: channels(nchannels)
      integer(kind=jpim), intent(in) :: lprofiles(nchannels)

!       Array arguments with intent in:

      type(profile_type)   , intent(in)  :: profiles(nprofiles)
      type(profile_type)   , intent(inout)  :: profiles_ad(nprofiles)
      Type(profile_aux)    , intent(in)  :: aux( nprofiles )
      Type(profile_aux)    , intent(inout)  :: aux_ad( nprofiles )
      type(rttov_coef   )  , intent(in)  :: coef
      type(transmission_scatt_ir_type) , intent(in)  :: transmission_scatt_ir
      type(transmission_scatt_ir_type) , intent(inout)  :: transmission_scatt_ir_ad
      type(transmission_scatt_ir_type) , intent(in)  :: transmission_scatt_ir_stream
      type(transmission_scatt_ir_type) , intent(inout)  :: transmission_scatt_ir_stream_ad
      type(rttov_coef_scatt_ir) , intent(in)  :: coef_scatt_ir
      Type(rttov_optpar_ir), intent(in)  :: optp
      Type(ircld_type)                   :: ircld
      Type(ircld_type)                   :: ircld_ad

      Type(raytracing_type),intent(in)   :: raytracing
      Type(raytracing_type),intent(inout):: raytracing_ad

!INTF

!     End of subroutine arguments

!       Local scalars:
      Integer(Kind=jpim) :: j,jl,ich,ich1,i,ii,ipf,ish,istream,k,kk,ityp,itmp,iconf,iae
      Integer(Kind=jpim) :: ioff,iang,iend,icount,icl,ist
      Real(Kind=jprb)    :: opd,opdsun,opd1
      Real(Kind=jprb)    :: absch
      Real(Kind=jprb)    :: scach
      Real(Kind=jprb)    :: extch
      Real(Kind=jprb)    :: aparh
      Real(Kind=jprb)    :: bparh
      Real(Kind=jprb)    :: afac
      Real(Kind=jprb)    :: efac
      Real(Kind=jprb)    :: sfac
      Real(Kind=jprb)    :: gfac
      Real(Kind=jprb)    :: sum
      Real(Kind=jprb)    :: sum1
      Real(Kind=jprb)    :: sum2
      Real(Kind=jprb)    :: sum3
      Real(Kind=jprb)    :: scattangle
      Real(Kind=jprb)    :: deltapice_ad
      Real(Kind=jprb)    :: deltapice_d
      Real(Kind=jprb)    :: deltapaer_ad
      Real(Kind=jprb)    :: deltapaer_d
      Real(Kind=jprb)    :: deltapwcl_d
      Real(Kind=jprb)    :: deltaaer
      Real(Kind=jprb)    :: deltaice
      Real(Kind=jprb)    :: deltawcl
      Real(Kind=jprb)    :: delth
      Real(Kind=jprb)    :: frach
      Real(Kind=jprb)    :: phasint
      Real(Kind=jprb)    :: musat
      Real(Kind=jprb)    :: musun
      Real(Kind=jprb)    :: phup
      Real(Kind=jprb)    :: phdo

      REAL(Kind=jprb)    :: phup_d
      REAL(Kind=jprb)    :: phdo_d
      REAL(Kind=jprb)    :: deltap_d
      REAL(Kind=jprb)    :: scattangle_d
      REAL(Kind=jprb)    :: musat_d
      REAL(Kind=jprb)    :: musun_d
      REAL(Kind=jprb)    :: frach_d
      REAL(Kind=jprb)    :: absch_d
      REAL(Kind=jprb)    :: scach_d
      REAL(Kind=jprb)    :: extch_d
      REAL(Kind=jprb)    :: aparh_d
      REAL(Kind=jprb)    :: bparh_d

!       Local arrays:  
!      REAL OPDPE      (KNCHPF,JPLAY)
!      REAL OPDPEAER   (KNCHPF,JPLAY)  
      Real(Kind=jprb)    :: opdpaerl   (nchannels,nlevels)
      Real(Kind=jprb)    :: opdpcldl   (nchannels,nlevels)
      Real(Kind=jprb)    :: opdpcldlsun(nchannels,nlevels)
      Real(Kind=jprb)    :: opdpaerlsun(nchannels,nlevels)
      Real(Kind=jprb)    :: cosan_aer  (coef_scatt_ir%fmv_aer_ph)
      Real(Kind=jprb)    :: cosan_wcl  (coef_scatt_ir%fmv_wcl_ph)
      Real(Kind=jprb)    :: cosan_icl  (coef_scatt_ir%fmv_icl_ph)
      Real(Kind=jprb)    :: pfac       (coef_scatt_ir%fmv_aer_ph)
      Real(Kind=jprb)    :: phash      (coef_scatt_ir%fmv_aer_ph)
      Real(Kind=jprb)    :: phasice    (coef_scatt_ir%fmv_icl_ph)
      Real(Kind=jprb)    :: phasice_d  (coef_scatt_ir%fmv_icl_ph)
      Real(Kind=jprb)    :: deltap  (coef_scatt_ir%fmv_icl_ph)
      Real(Kind=jprb)    :: phash_d (coef_scatt_ir%fmv_aer_ph)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----End of header-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RTTOV_OPDPSCATTIR_AD',0_jpim,ZHOOK_HANDLE)
      IANG=360_jpim/(JPAZN+1)
      IEND=IANG*JPAZN

      OPD             =0._jprb
      OPDSUN          =0._jprb
      FRACH           =0._jprb
      ABSCH           =0._jprb
      SCACH           =0._jprb
      EXTCH           =0._jprb
      APARH           =0._jprb
      BPARH           =0._jprb
      PHASINT         =0._jprb
      SCATTANGLE      =0._jprb
      MUSAT           =0._jprb
      MUSUN           =0._jprb
      PHDO            =0._jprb
      PHUP            =0._jprb
      PHASH           =0._jprb
      phasice         =0._jprb
      deltapice_ad    =0._jprb
      deltapaer_ad    =0._jprb
      

!      OPDPA(:,:)      =0
!      OPDPS(:,:)      =0
!      OPDPE(:,:)      =0
!      GPAR (:,:)      =0
!       transmission_scatt_ir_ad%opdpaaer(:,:)=0._jprb
!       transmission_scatt_ir_ad%opdpsaer(:,:)=0._jprb
!      OPDPEAER(:,:)   =0
!       transmission_scatt_ir_ad%gparaer(:,:) =0._jprb
!      GPARAERA(:,:)   =0
!      AZPHAERDO(:,:)  =0
!      AZPHAERUP(:,:)  =0
!      AZPHDO(:,:)     =0
!      AZPHUP(:,:)     =0
!      AZPHAERUPA(:,:) =0
!      AZPHAERDOA(:,:) =0
!      OPDPAA(:,:)     =0
      opdpaerl(:,:)    =0._jprb
      opdpaerlsun(:,:) =0._jprb
      opdpcldl(:,:)    =0._jprb
      opdpcldlsun(:,:) =0._jprb
!      transmission_scatt_ir_ad%opdpaerla(:,:)=0._jprb
!      OPDPCLDL(:,:)   =0
!      OPDPCLDLA(:,:)  =0
!      OPDPAER(:,:)    =0
!      OPDPCLD(:,:)    =0
!      OPDPCLDLSUN(:,:)=0
!      OPDPAERLSUN(:,:)=0
!      PROFAER(:,:,:)  =0
!      PROFCLD(:,:,:)  =0

!-----Compute optical parameters for each stream------------------------------------------

      do j=nchannels,1,-1
        ich =channels(j) 
        ipf =lprofiles(j)

        do ist=ircld%nstream(ipf),0,-1
          if(ist==0)then
            IF(addaerosl)THEN
              do jl=nlevels,1,-1
                opd = opd+transmission_scatt_ir_stream_ad%opdpac(IST,J,JL)

                transmission_scatt_ir_stream_ad%opdpacl(ist,j,jl)=                  &
                            & transmission_scatt_ir_stream_ad%opdpacl(ist,j,jl)+opd 

                opdpaerl(j,jl) = opdpaerl(j,jl)                                        + &
                            & transmission_scatt_ir_stream_ad%opdpacl(ist,j,jl) 

                  if(profiles(ipf)%addsolar)then
                    if(coef%ss_val_chn(ich)==1)then
                      opdsun              = opdsun                                     + &
                              & transmission_scatt_ir_stream_ad%opdpacsun(ist,j,jl) 
                      transmission_scatt_ir_stream_ad%opdpaclsun(ist,j,jl)=         &
                              & transmission_scatt_ir_stream_ad%opdpaclsun(ist,j,jl)+ &
                              & opdsun 
                      opdpaerlsun(j,jl)   = opdpaerlsun(j,jl)                          + &
                              & transmission_scatt_ir_stream_ad%opdpaclsun(ist,j,jl) 
                      transmission_scatt_ir_ad%opdpsaer(j,jl)      =                     &
                              & transmission_scatt_ir_ad%opdpsaer(j,jl)                  + &
                              & transmission_scatt_ir_stream_ad%opdpsca (ist,j,jl)  * &
                              & (raytracing%pathsat(jl,ipf)                             + &
                              & raytracing%pathsun(jl,ipf))*coef%ff_gam(ich) 
                      raytracing_ad%pathsat(jl,ipf) = raytracing_ad%pathsat(jl,ipf)  + &
                              & transmission_scatt_ir_stream_ad%opdpsca (ist,j,jl)  * &
                              & transmission_scatt_ir%opdpsaer(j,jl)*coef%ff_gam(ich) 
                      raytracing_ad%pathsun(jl,ipf) = raytracing_ad%pathsun(jl,ipf)  + &
                             & transmission_scatt_ir_stream_ad%opdpsca (ist,j,jl)   * &
                             & transmission_scatt_ir%opdpsaer(j,jl)*coef%ff_gam(ich) 
                      transmission_scatt_ir_ad%opdpaaer(j,jl)      =                     &
                             & transmission_scatt_ir_ad%opdpaaer(j,jl)                   + &
                             & transmission_scatt_ir_stream_ad%opdpabs (ist,j,jl)   * &
                             & (raytracing%pathsat(jl,ipf)                              + &
                             & raytracing%pathsun(jl,ipf))*coef%ff_gam(ich) 
                      raytracing_ad%pathsat(jl,ipf) = raytracing_ad%pathsat(jl,ipf)  + &
                             & transmission_scatt_ir_stream_ad%opdpabs (ist,j,jl)   * &
                             & transmission_scatt_ir%opdpaaer(j,jl)*coef%ff_gam(ich) 
                      raytracing_ad%pathsun(jl,ipf) = raytracing_ad%pathsun(jl,ipf)  + &
                             & transmission_scatt_ir_stream_ad%opdpabs (ist,j,jl)   * &
                             & transmission_scatt_ir%opdpaaer(j,jl)*coef%ff_gam(ich) 
                      transmission_scatt_ir_ad%azphaerdoa(j,jl)    =                     &
                             & transmission_scatt_ir_ad%azphaerdoa(j,jl)                 + &
                             & transmission_scatt_ir_stream_ad%azphacdo(ist,j,jl) 
                      transmission_scatt_ir_ad%azphaerupa(j,jl)    =                     &
                             & transmission_scatt_ir_ad%azphaerupa(j,jl)                 + &
                             & transmission_scatt_ir_stream_ad%azphacup(ist,j,jl) 
                      transmission_scatt_ir_ad%gparaer   (j,jl)    =                     &
                             & transmission_scatt_ir_ad%gparaer(j,jl)                    + &
                             & transmission_scatt_ir_stream_ad%bcksp(ist,j,jl) 
                    endif
                  endif
              enddo
              opd=0._jprb
              opdsun=0._jprb

            else if((.not.addaerosl).and.(addclouds))then 
              transmission_scatt_ir_stream_ad%opdpaclsun(ist,j,:)=0._jprb
              transmission_scatt_ir_stream_ad%OPDPACSUN(IST,J,:) =0._jprb
              transmission_scatt_ir_stream_ad%OPDPACL(IST,J,:)   =0._jprb
              transmission_scatt_ir_stream_ad%opdpac(ist,j,:)    =0._jprb
              transmission_scatt_ir_stream_ad%azphacup(ist,j,:)    =0._jprb
              transmission_scatt_ir_stream_ad%azphacdo(ist,j,:)    =0._jprb
            endif

          else
            if(addclouds)then
              do  jl=nlevels,1,-1

!                opdsun              = opdsun                                             + &
!                              transmission_scatt_ir_stream_ad%opdpacsun(ist,j,jl)

                opd                 = opd                                                + &
                              & transmission_scatt_ir_stream_ad%opdpac(ist,j,jl) 

!                transmission_scatt_ir_stream_ad%opdpaclsun(ist,j,jl)=                 &
!                              transmission_scatt_ir_stream_ad%opdpaclsun(ist,j,jl)  + &
!                              opdsun

                transmission_scatt_ir_stream_ad%opdpacl(ist,j,jl)   =                 &
                              & transmission_scatt_ir_stream_ad%opdpacl(ist,j,jl)+opd 

!                opdpcldlsun(j,jl)   = opdpcldlsun(j,jl)                                  + &
!                              transmission_scatt_ir_stream_ad%opdpaclsun(ist,j,jl)  * &
!                              ircld%icldarr(ist,jl,ipf)

!                opdpaerlsun(j,jl)   = opdpaerlsun(j,jl)                                  + &
!                              transmission_scatt_ir_stream_ad%opdpaclsun(ist,j,jl)

                opdpcldl(j,jl)      = opdpcldl(j,jl)                                     + &
                              & transmission_scatt_ir_stream_ad%opdpacl(ist,j,jl)     * &
                              & ircld%icldarr(ist,jl,ipf) 

                opdpaerl(j,jl)      = opdpaerl(j,jl)                                     + &
                              & transmission_scatt_ir_stream_ad%opdpacl(ist,j,jl) 

                  if(profiles(IPF)%addsolar)then
                    if(coef%ss_val_chn(ich)==1)then

                      opdsun              = opdsun                                             + &
                              & transmission_scatt_ir_stream_ad%opdpacsun(ist,j,jl) 

                      transmission_scatt_ir_stream_ad%opdpaclsun(ist,j,jl)=                 &
                              & transmission_scatt_ir_stream_ad%opdpaclsun(ist,j,jl)  + &
                              & opdsun 

                      opdpcldlsun(j,jl)   = opdpcldlsun(j,jl)                                  + &
                              & transmission_scatt_ir_stream_ad%opdpaclsun(ist,j,jl)  * &
                              & ircld%icldarr(ist,jl,ipf) 

                      opdpaerlsun(j,jl)   = opdpaerlsun(j,jl)                                  + &
                              & transmission_scatt_ir_stream_ad%opdpaclsun(ist,j,jl) 


                      if((ircld%icldarr(ist,jl,ipf)*transmission_scatt_ir%opdps(j,jl)   + &
                                 & transmission_scatt_ir%opdpsaer(j,jl))/=0._jprb)then 

                        raytracing_ad%PATHSUN(JL,ipf)=raytracing_ad%PATHSUN(JL,ipf)    + &
                             & transmission_scatt_ir_stream_ad%OPDPSCA (IST,J,JL)     * &
                             & coef%ff_gam(ICH)                                            * &
                             & ircld%ICLDARR(IST,JL,ipf)*transmission_scatt_ir%OPDPS(J,JL) 

                        raytracing_ad%PATHSUN(JL,ipf)=raytracing_ad%PATHSUN(JL,ipf)    + &
                             & transmission_scatt_ir_stream_ad%OPDPSCA (IST,J,JL)     * &
                             & coef%ff_gam(ICH)                                            * &
                             & transmission_scatt_ir%OPDPSAER(J,JL) 

                        transmission_scatt_ir_ad%OPDPS(J,JL)=                              &
                             & transmission_scatt_ir_ad%OPDPS(J,JL)                        + &
                             & transmission_scatt_ir_stream_ad%OPDPSCA (IST,J,JL)     * &
                             & ircld%ICLDARR(IST,JL,ipf)                                  * &
                             & (raytracing%PATHSAT(JL,ipf)                                + &
                             & raytracing%PATHSUN(JL,ipf))*coef%ff_gam(ICH) 

                        transmission_scatt_ir_ad%OPDPSAER(J,JL)=                           &
                             & transmission_scatt_ir_ad%OPDPSAER(J,JL)                     + &
                             & transmission_scatt_ir_stream_ad%OPDPSCA (IST,J,JL)     * &
                             & (raytracing%PATHSAT(JL,ipf)                                + &
                             & raytracing%PATHSUN(JL,ipf))* coef%ff_gam(ICH) 

                        raytracing_ad%PATHSAT(JL,ipf)=raytracing_ad%PATHSAT(JL,ipf)    + &
                            & transmission_scatt_ir_stream_ad%OPDPSCA (IST,J,JL)      * &
                            & coef%ff_gam(ICH)              * &
                            & ircld%ICLDARR(IST,JL,ipf)*transmission_scatt_ir%OPDPS(J,JL) 

                        raytracing_ad%PATHSAT(JL,ipf)=raytracing_ad%PATHSAT(JL,ipf)    + &
                            & transmission_scatt_ir_stream_ad%OPDPSCA (IST,J,JL)      * &
                            & coef%ff_gam(ICH)                                             * &
                            & transmission_scatt_ir%OPDPSAER(J,JL) 


                        raytracing_ad%PATHSUN(JL,ipf)=raytracing_ad%PATHSUN(JL,ipf)    + &
                            & transmission_scatt_ir_stream_ad%OPDPABS (IST,J,JL)      * &
                            & coef%ff_gam(ICH)              * &
                            & ircld%ICLDARR(IST,JL,ipf)*transmission_scatt_ir%OPDPA(J,JL) 

                        raytracing_ad%PATHSUN(JL,ipf)=raytracing_ad%PATHSUN(JL,ipf)    + &
                            & transmission_scatt_ir_stream_ad%OPDPABS (IST,J,JL)      * &
                            & coef%ff_gam(ICH)              * &
                            & transmission_scatt_ir%OPDPAAER(J,JL) 

                        transmission_scatt_ir_ad%OPDPA(J,JL)=                              &
                            & transmission_scatt_ir_ad%OPDPA(J,JL)                         + &
                            & transmission_scatt_ir_stream_ad%OPDPABS (IST,J,JL)      * &
                            & ircld%ICLDARR(IST,JL,ipf)                                   * &
                            & (raytracing%PATHSAT(JL,ipf)                                 + &
                            & raytracing%PATHSUN(JL,ipf))*coef%ff_gam(ICH) 

                        transmission_scatt_ir_ad%OPDPAAER(J,JL)=                           &
                            & transmission_scatt_ir_ad%OPDPAAER(J,JL)                      + &
                            & transmission_scatt_ir_stream_ad%OPDPABS (IST,J,JL)      * &
                            & (raytracing%PATHSAT(JL,ipf)                                 + &
                            & raytracing%PATHSUN(JL,ipf))*coef%ff_gam(ICH)  

                        raytracing_ad%PATHSAT(JL,ipf)=raytracing_ad%PATHSAT(JL,ipf)    + &
                            & transmission_scatt_ir_stream_ad%OPDPABS (IST,J,JL)      * &
                            & coef%ff_gam(ICH)                                             * &
                            & ircld%ICLDARR(IST,JL,ipf)*transmission_scatt_ir%OPDPA(J,JL) 

                        raytracing_ad%PATHSAT(JL,ipf)=raytracing_ad%PATHSAT(JL,ipf)    + &
                            & transmission_scatt_ir_stream_ad%OPDPABS (IST,J,JL)      * &
                            & coef%ff_gam(ICH)                                             * &
                            & transmission_scatt_ir%OPDPAAER(J,JL) 

 
                        transmission_scatt_ir_ad%OPDPSAER(J,JL)=                           &
                            & transmission_scatt_ir_ad%OPDPSAER(J,JL)                      - &
                            & transmission_scatt_ir_stream_ad%BCKSP   (IST,J,JL)      * &
                            & transmission_scatt_ir%GPAR  (J,JL)                           * &
                            & transmission_scatt_ir%OPDPS(J,JL)                            * &
                            & ircld%ICLDARR(IST,JL,ipf)                                   / &
                            & (ircld%ICLDARR(IST,JL,ipf)*transmission_scatt_ir%OPDPS(J,JL)+ &
                            & transmission_scatt_ir%OPDPSAER(J,JL))**2 

                        transmission_scatt_ir_ad%OPDPS(J,JL)=                              &
                            & transmission_scatt_ir_ad%OPDPS(J,JL)                         - &
                            & transmission_scatt_ir_stream_ad%BCKSP   (IST,J,JL)      * &
                            & ircld%ICLDARR(IST,JL,ipf)                                   * &
                            & transmission_scatt_ir%GPAR  (J,JL)                           * &
                            & transmission_scatt_ir%OPDPS(J,JL)                            / &
                            & (ircld%ICLDARR(IST,JL,ipf)*transmission_scatt_ir%OPDPS(J,JL)+ &
                            & transmission_scatt_ir%OPDPSAER(J,JL))**2 

                        transmission_scatt_ir_ad%OPDPS(J,JL)=                              &
                            & transmission_scatt_ir_ad%OPDPS(J,JL)                         + &
                            & transmission_scatt_ir_stream_ad%BCKSP   (IST,J,JL)      * &
                            & ircld%ICLDARR(IST,JL,ipf)                                   * &
                            & transmission_scatt_ir%GPAR  (J,JL)                           / &
                            & (ircld%ICLDARR(IST,JL,ipf)*transmission_scatt_ir%OPDPS(J,JL)+ &
                            & transmission_scatt_ir%OPDPSAER(J,JL)) 

                        transmission_scatt_ir_ad%GPAR  (J,JL)=                             &
                            & transmission_scatt_ir_ad%GPAR  (J,JL)                        + &
                            & transmission_scatt_ir_stream_ad%BCKSP   (IST,J,JL)      * &
                            & transmission_scatt_ir%OPDPS(J,JL)                            * &
                            & ircld%ICLDARR(IST,JL,ipf)                                   / &
                            & (ircld%ICLDARR(IST,JL,ipf)*transmission_scatt_ir%OPDPS(J,JL)+ &
                            & transmission_scatt_ir%OPDPSAER(J,JL)) 

                        transmission_scatt_ir_ad%OPDPSAER(J,JL)=                           &
                            & transmission_scatt_ir_ad%OPDPSAER(J,JL)                      - &
                            & transmission_scatt_ir_stream_ad%BCKSP   (IST,J,JL)      * &
                            & transmission_scatt_ir%GPARAER   (J,JL)                       * &
                            & transmission_scatt_ir%OPDPSAER(J,JL)                         / &
                            & (ircld%ICLDARR(IST,JL,ipf)*transmission_scatt_ir%OPDPS(J,JL)+ &
                            & transmission_scatt_ir%OPDPSAER(J,JL))**2 

                        transmission_scatt_ir_ad%OPDPS(J,JL)                             = &
                            & transmission_scatt_ir_ad%OPDPS(J,JL)                         - &
                            & transmission_scatt_ir_stream_ad%BCKSP   (IST,J,JL)      * &
                            & ircld%ICLDARR(IST,JL,ipf)                                   * &
                            & transmission_scatt_ir%GPARAER   (J,JL)                       * &
                            & transmission_scatt_ir%OPDPSAER(J,JL)                         / &
                            & (ircld%ICLDARR(IST,JL,ipf)*transmission_scatt_ir%OPDPS(J,JL)+ &
                            & transmission_scatt_ir%OPDPSAER(J,JL))**2 

                        transmission_scatt_ir_ad%OPDPSAER(J,JL)=                           &
                            & transmission_scatt_ir_ad%OPDPSAER(J,JL)                      + &
                            & transmission_scatt_ir_stream_ad%BCKSP   (IST,J,JL)      * &
                            & transmission_scatt_ir%GPARAER   (J,JL)                       / &
                            & (ircld%ICLDARR(IST,JL,ipf)*transmission_scatt_ir%OPDPS(J,JL)+ &
                            & transmission_scatt_ir%OPDPSAER(J,JL)) 

                        transmission_scatt_ir_ad%GPARAER   (J,JL)=                         &
                            & transmission_scatt_ir_ad%GPARAER   (J,JL)                    + &
                            & transmission_scatt_ir_stream_ad%BCKSP   (IST,J,JL)      * &
                            & transmission_scatt_ir%OPDPSAER(J,JL)                         / &
                            & (ircld%ICLDARR(IST,JL,ipf)*transmission_scatt_ir%OPDPS(J,JL)+ &
                            & transmission_scatt_ir%OPDPSAER(J,JL)) 


                        transmission_scatt_ir_ad%OPDPSAER(J,JL)=                           &
                            & transmission_scatt_ir_ad%OPDPSAER(J,JL)                      - &
                            & transmission_scatt_ir_stream_ad%AZPHACDO(IST,J,JL)      * &
                            & transmission_scatt_ir%AZPHDO(J,JL)                           * &
                            & transmission_scatt_ir%OPDPS(J,JL)*ircld%ICLDARR(IST,JL,ipf) / &
                            & (ircld%ICLDARR(IST,JL,ipf)*transmission_scatt_ir%OPDPS(J,JL)+ &
                            & transmission_scatt_ir%OPDPSAER(J,JL))**2 

                        transmission_scatt_ir_ad%OPDPS(J,JL)=                              &
                            & transmission_scatt_ir_ad%OPDPS(J,JL)                         - &
                            & transmission_scatt_ir_stream_ad%AZPHACDO(IST,J,JL)      * &
                            & ircld%ICLDARR(IST,JL,ipf)                                   * &
                            & transmission_scatt_ir%AZPHDO(J,JL)                           * &
                            & transmission_scatt_ir%OPDPS(J,JL)                            / &
                            & (ircld%ICLDARR(IST,JL,ipf)*transmission_scatt_ir%OPDPS(J,JL)+ &
                            & transmission_scatt_ir%OPDPSAER(J,JL))**2 

                        transmission_scatt_ir_ad%OPDPS(J,JL)=                              &
                            & transmission_scatt_ir_ad%OPDPS(J,JL)                         + &
                            & transmission_scatt_ir_stream_ad%AZPHACDO(IST,J,JL)      * &
                            & ircld%ICLDARR(IST,JL,ipf)                                   * &
                            & transmission_scatt_ir%AZPHDO(J,JL)                           / &
                            & (ircld%ICLDARR(IST,JL,ipf)*transmission_scatt_ir%OPDPS(J,JL)+ &
                            & transmission_scatt_ir%OPDPSAER(J,JL))  

                         transmission_scatt_ir_ad%AZPHDO(J,JL)=                            &
                            & transmission_scatt_ir_ad%AZPHDO(J,JL)                        + &
                            & transmission_scatt_ir_stream_ad%AZPHACDO(IST,J,JL)      * &
                            & transmission_scatt_ir%OPDPS(J,JL)                            * &
                            & ircld%ICLDARR(IST,JL,ipf)                                   / &
                            & (ircld%ICLDARR(IST,JL,ipf)*transmission_scatt_ir%OPDPS(J,JL)+ &
                            & transmission_scatt_ir%OPDPSAER(J,JL)) 

                         transmission_scatt_ir_ad%OPDPSAER(J,JL)=                          &
                            & transmission_scatt_ir_ad%OPDPSAER(J,JL)                      - &
                            & transmission_scatt_ir_stream_ad%AZPHACDO(IST,J,JL)      * &
                            & transmission_scatt_ir%AZPHAERDOA(J,JL)                       * &
                            & transmission_scatt_ir%OPDPSAER(J,JL)                         / &
                            & (ircld%ICLDARR(IST,JL,ipf)*transmission_scatt_ir%OPDPS(J,JL)+ &
                            & transmission_scatt_ir%OPDPSAER(J,JL))**2 

                         transmission_scatt_ir_ad%OPDPS(J,JL)=                             &
                            & transmission_scatt_ir_ad%OPDPS(J,JL)                         - &
                            & transmission_scatt_ir_stream_ad%AZPHACDO(IST,J,JL)      * &
                            & ircld%ICLDARR(IST,JL,ipf)                                   * &
                            & transmission_scatt_ir%AZPHAERDOA(J,JL)                       * &
                            & transmission_scatt_ir%OPDPSAER(J,JL)                         / &
                            & (ircld%ICLDARR(IST,JL,ipf)*transmission_scatt_ir%OPDPS(J,JL)+ &
                            & transmission_scatt_ir%OPDPSAER(J,JL))**2 

                         transmission_scatt_ir_ad%OPDPSAER(J,JL)=                          &
                            & transmission_scatt_ir_ad%OPDPSAER(J,JL)                      + &
                            & transmission_scatt_ir_stream_ad%AZPHACDO(IST,J,JL)      * &
                            & transmission_scatt_ir%AZPHAERDOA(J,JL)                       / &
                            & (ircld%ICLDARR(IST,JL,ipf)*transmission_scatt_ir%OPDPS(J,JL)+ &
                            & transmission_scatt_ir%OPDPSAER(J,JL)) 

                          transmission_scatt_ir_ad%AZPHAERDOA(J,JL)=                       &
                            & transmission_scatt_ir_ad%AZPHAERDOA(J,JL)                    + &
                            & transmission_scatt_ir_stream_ad%AZPHACDO(IST,J,JL)      * &
                            & transmission_scatt_ir%OPDPSAER(J,JL)                         / &
                            & (ircld%ICLDARR(IST,JL,ipf)*transmission_scatt_ir%OPDPS(J,JL)+ &
                            & transmission_scatt_ir%OPDPSAER(J,JL))

                          transmission_scatt_ir_ad%OPDPSAER(J,JL)=                         &
                            & transmission_scatt_ir_ad%OPDPSAER(J,JL)                      - &
                            & transmission_scatt_ir_stream_ad%AZPHACUP(IST,J,JL)      * &
                            & transmission_scatt_ir%AZPHUP(J,JL)                           * &
                            & transmission_scatt_ir%OPDPS(J,JL)*ircld%ICLDARR(IST,JL,ipf) / &
                            & (ircld%ICLDARR(IST,JL,ipf)*transmission_scatt_ir%OPDPS(J,JL)+ &
                            & transmission_scatt_ir%OPDPSAER(J,JL))**2 

                          transmission_scatt_ir_ad%OPDPS(J,JL)=                            &
                            & transmission_scatt_ir_ad%OPDPS(J,JL)                         - &
                             & transmission_scatt_ir_stream_ad%AZPHACUP(IST,J,JL)     * &
                            & ircld%ICLDARR(IST,JL,ipf)                                   * &
                            & transmission_scatt_ir%AZPHUP(J,JL)                           * &
                            & transmission_scatt_ir%OPDPS(J,JL)                            / &
                            & (ircld%ICLDARR(IST,JL,ipf)*transmission_scatt_ir%OPDPS(J,JL)+ &
                            & transmission_scatt_ir%OPDPSAER(J,JL))**2 

                          transmission_scatt_ir_ad%OPDPS(J,JL)=                            &
                            & transmission_scatt_ir_ad%OPDPS(J,JL)                         + &
                            & transmission_scatt_ir_stream_ad%AZPHACUP(IST,J,JL)      * &
                            & ircld%ICLDARR(IST,JL,ipf)                                   * &
                            & transmission_scatt_ir%AZPHUP(J,JL)                           / &
                            & (ircld%ICLDARR(IST,JL,ipf)*transmission_scatt_ir%OPDPS(J,JL)+ &
                            & transmission_scatt_ir%OPDPSAER(J,JL)) 

                          transmission_scatt_ir_ad%AZPHUP(J,JL)=                           &
                            & transmission_scatt_ir_ad%AZPHUP(J,JL)                        + &
                            & transmission_scatt_ir_stream_ad%AZPHACUP(IST,J,JL)      * &
                            & transmission_scatt_ir%OPDPS(J,JL)*ircld%ICLDARR(IST,JL,ipf) / &
                            & (ircld%ICLDARR(IST,JL,ipf)*transmission_scatt_ir%OPDPS(J,JL)+ &
                            & transmission_scatt_ir%OPDPSAER(J,JL)) 

                          transmission_scatt_ir_ad%OPDPSAER(J,JL)=                         &
                            & transmission_scatt_ir_ad%OPDPSAER(J,JL)                      - &
                            & transmission_scatt_ir_stream_ad%AZPHACUP(IST,J,JL)      * &
                            & transmission_scatt_ir%AZPHAERUPA(J,JL)                       * &
                            & transmission_scatt_ir%OPDPSAER(J,JL)                         / &
                            & (ircld%ICLDARR(IST,JL,ipf)*transmission_scatt_ir%OPDPS(J,JL)+ &
                            & transmission_scatt_ir%OPDPSAER(J,JL))**2 

                          transmission_scatt_ir_ad%OPDPS(J,JL)=                            &
                            & transmission_scatt_ir_ad%OPDPS(J,JL)                         - &
                            & transmission_scatt_ir_stream_ad%AZPHACUP(IST,J,JL)      * &
                            & ircld%ICLDARR(IST,JL,ipf)                                   * &
                            & transmission_scatt_ir%AZPHAERUPA(J,JL)                       * &
                            & transmission_scatt_ir%OPDPSAER(J,JL)                         / &
                            & (ircld%ICLDARR(IST,JL,ipf)*transmission_scatt_ir%OPDPS(J,JL)+ &
                            & transmission_scatt_ir%OPDPSAER(J,JL))**2 

                          transmission_scatt_ir_ad%OPDPSAER(J,JL)=                         &
                            & transmission_scatt_ir_ad%OPDPSAER(J,JL)                      + &
                            & transmission_scatt_ir_stream_ad%AZPHACUP(IST,J,JL)      * &
                            & transmission_scatt_ir%AZPHAERUPA(J,JL)                       / &
                            & (ircld%ICLDARR(IST,JL,ipf)                                  * &
                            & transmission_scatt_ir%OPDPS(J,JL)                            + &
                            & transmission_scatt_ir%OPDPSAER(J,JL)) 

                          transmission_scatt_ir_ad%AZPHAERUPA(J,JL)=                       &
                            & transmission_scatt_ir_ad%AZPHAERUPA(J,JL)                    + &
                            & transmission_scatt_ir_stream_ad%AZPHACUP(IST,J,JL)      * &
                            & transmission_scatt_ir%OPDPSAER(J,JL)                         / &
                            & (ircld%ICLDARR(IST,JL,ipf)*transmission_scatt_ir%OPDPS(J,JL)+ &
                            & transmission_scatt_ir%OPDPSAER(J,JL))                                                                 

                      else
                        transmission_scatt_ir_stream_ad%AZPHACUP(IST,J,JL)=0._jprb
                        transmission_scatt_ir_stream_ad%AZPHACDO(IST,J,JL)=0._jprb
                        transmission_scatt_ir_stream_ad%BCKSP   (IST,J,JL)=0._jprb
                        transmission_scatt_ir_stream_ad%OPDPSCA (IST,J,JL)=0._jprb
                        transmission_scatt_ir_stream_ad%OPDPABS (IST,J,JL)=0._jprb
                      endif
                    endif
                  endif
              enddo
              opd=0._jprb
              opdsun=0._jprb
            endif
          endif
        enddo
      enddo

!-------------------------------------------------------------------------------
!         2.   CALCULATE OPTICAL DEPTHS OF CLOUDS
!-------------------------------------------------------------------------------
      if(addclouds)then
        do j=nchannels,1,-1
        ich = channels(j)
        ipf = lprofiles(j)
        ish = profiles(ipf)%ish

!        IOFF=NUMAE

          do jl=nlevels,1,-1

            if(ircld%cldtyp(jl,ipf)/=0_jpim)THEN

              ityp = ircld%cldtyp (jl,ipf)
              iconf= ityp

!             ITMP = ITEMP  (JL,IPF)
!             ICONF= CLDTYP (JL,IPF)+ITEMP(JL,IPF)-1

              if(profiles(ipf)%addsolar)then
                if(coef%ss_val_chn(ich)==1)then
                  ich1=ich-coef_scatt_ir % fmv_wcl_pha_ioff+1

!---------------Compute cloud  optical parameters ----------------------------------------

                  transmission_scatt_ir_ad%OPDPCLDLA(J,JL) =                             &
                          & transmission_scatt_ir_ad%OPDPCLDLA(J,JL)                     + &
                          & OPDPCLDLSUN(J,JL)                                            * &
                          & (raytracing%PATHSAT(JL,ipf)+raytracing%PATHSUN(JL,ipf))    * &
                          & coef%ff_gam(ICH)  

                  raytracing_ad%PATHSAT(JL,ipf)= raytracing_ad%PATHSAT(JL,ipf)       + &
                          & OPDPCLDLSUN(J,JL)*transmission_scatt_ir%OPDPCLDLA(J,JL)      * &
                          & coef%ff_gam(ICH)  

                  raytracing_ad%PATHSUN(JL,ipf)= raytracing_ad%PATHSUN(JL,ipf)       + &
                          & OPDPCLDLSUN(J,JL)*transmission_scatt_ir%OPDPCLDLA(J,JL)      * &
                          & coef%ff_gam(ICH) 
                endif
              endif

              transmission_scatt_ir_ad%OPDPCLDLA(J,JL)=                                  &
                          & transmission_scatt_ir_ad%OPDPCLDLA(J,JL)                     + &
                          & OPDPCLDL(J,JL)*raytracing%PATHSAT(JL,ipf)                   * &
                          & coef%ff_gam(ICH)  

              raytracing_ad%PATHSAT(JL,ipf)=raytracing_ad%PATHSAT(JL,ipf)            + &
                          & OPDPCLDL(J,JL)*transmission_scatt_ir%OPDPCLDLA(J,JL)         * &
                          & coef%ff_gam(ICH)  


              transmission_scatt_ir_ad%OPDPA(J,JL)    =                                  &
                          & transmission_scatt_ir_ad%OPDPA(J,JL)                         + &
                          & transmission_scatt_ir_ad%OPDPCLDLA(J,JL) 

              transmission_scatt_ir_ad%OPDPS(J,JL)    =                                  &
                          & transmission_scatt_ir_ad%OPDPS(J,JL)                         + &
                          & transmission_scatt_ir_ad%OPDPCLDLA(J,JL)                     * &
                          & transmission_scatt_ir%GPAR (J,JL) 

              transmission_scatt_ir_ad%GPAR (J,JL)    =                                  &
                          & transmission_scatt_ir_ad%GPAR (J,JL)                         + &
                          & transmission_scatt_ir_ad%OPDPCLDLA(J,JL)                     * &
                          & transmission_scatt_ir%OPDPS(J,JL) 

!              transmission_scatt_ir_ad%GPAR (J,JL)    = 0._jprb

!              profiles_ad(IPF)%cloud(Ityp,JL)= profiles_ad(IPF)%cloud(Ityp,JL)       + &
!                          OPDPE(J,JL)         * &
!                          CONFAC(ICONF)                            * &
!                          EXTC(ICH,IOFF+ITYP,ITMP)*LTICK_D(90-JL,IPF)

!              LTICK(90-JL,IPF)    = LTICK(90-JL,IPF)+OPDPE(J,JL)             * &
!                                             PROFCLD_D(ITYP,JL,IPF)          * &
!                                    CONFAC(ICONF)*EXTC(ICH,IOFF+ITYP,ITMP)


!-----------------------------------------------------------------------------------------
!                 For water clouds use stored optical parameters
!-----------------------------------------------------------------------------------------

            if(ityp<=5_jpim)then

              transmission_scatt_ir_ad%GPAR (J,JL)    = 0._jprb

              profiles_ad(IPF)%cloud(Ityp,JL)=  profiles_ad(IPF)%cloud(Ityp,JL)      + &
                          & transmission_scatt_ir_ad%OPDPS(J,JL)                         * &
                          & coef_scatt_ir%CONFAC(ICONF)                                  * &
                          & optp%optpwcl(ityp)%sca(ich,1)                                * &
                          & raytracing%LTICK(nlevels+1-JL,IPF) 

              raytracing_ad%LTICK(nlevels+1-JL,IPF) =                                   &
                          & raytracing_ad%LTICK(nlevels+1-JL,IPF)                       + &
                          & transmission_scatt_ir_ad%OPDPS(J,JL)                         * &
                          & profiles(IPF)%cloud(Ityp,JL)                                * &
                          & coef_scatt_ir%CONFAC(ICONF)*optp%optpwcl(ityp)%sca(ich,1) 

              profiles_ad(IPF)%cloud(Ityp,JL)= profiles_ad(IPF)%cloud(Ityp,JL)       +  &
                          & transmission_scatt_ir_ad%OPDPA(J,JL)                         * &
                          & coef_scatt_ir%CONFAC(ICONF)                                  * &
                          & optp%optpwcl(ityp)%abs(ich,1)                                * &
                          & raytracing%LTICK(nlevels+1-JL,IPF) 

              raytracing_ad%LTICK(nlevels+1-JL,IPF) =                                   &
                          & raytracing_ad%LTICK(nlevels+1-JL,IPF)                       + &
                          & transmission_scatt_ir_ad%OPDPA(J,JL)                         * &
                          & profiles(IPF)%cloud(Ityp,JL)                                * &
                          & coef_scatt_ir%CONFAC(ICONF)*optp%optpwcl(ityp)%abs(ich,1) 

            else

!-----------------------------------------------------------------------------------------
!                 For ice clouds optical parameters are computed using regression
!                 coefficients
!-----------------------------------------------------------------------------------------


              aux_ad(ipf)%dg(jl)=aux_ad(ipf)%dg(jl)+transmission_scatt_ir_ad%GPAR (J,JL) * &
                      & optp%optpicl(ish)%bpr(ich,2) 

              aux_ad(ipf)%dg(jl)=aux_ad(ipf)%dg(jl)+transmission_scatt_ir_ad%GPAR (J,JL) * &
                       & 2*aux(ipf)%dg(jl)*optp%optpicl(ish)%bpr(ich,3) 

              aux_ad(ipf)%dg(jl)=aux_ad(ipf)%dg(jl)+transmission_scatt_ir_ad%GPAR (J,JL) * &
                        & 3*aux(ipf)%dg(jl)**2*optp%optpicl(ish)%bpr(ich,4) 



              raytracing_ad%LTICK(nlevels+1-JL,IPF)=raytracing_ad%LTICK(nlevels+1-JL,IPF) + &
                     & transmission_scatt_ir_ad%OPDPS(J,JL)  *profiles(IPF)%cloud(Ityp,JL)* &
                     & (optp%optpicl(ish)%sca(ich,1)                                          + &
                     & optp%optpicl(ish)%sca(ich,2)*aux(ipf)%dg(jl)                           + &
                     & optp%optpicl(ish)%sca(ich,3)/aux(ipf)%dg(jl)                           + &
                     & optp%optpicl(ish)%sca(ich,4)/aux(ipf)%dg(jl)**2) 

              aux_ad(ipf)%dg(jl)=aux_ad(ipf)%dg(jl)-transmission_scatt_ir_ad%OPDPS(J,JL) * &
                    & optp%optpicl(ish)%sca(ich,4)                         * &
                     & profiles(IPF)%cloud(Ityp,JL)*raytracing%LTICK(nlevels+1-JL,IPF)  * &
                     & 2._jprb/aux(ipf)%dg(jl)**3 

              aux_ad(ipf)%dg(jl)=aux_ad(ipf)%dg(jl)-transmission_scatt_ir_ad%OPDPS(J,JL) * &
                   & optp%optpicl(ish)%sca(ich,3)                         * &
                      & profiles(IPF)%cloud(Ityp,JL)*raytracing%LTICK(nlevels+1-JL,IPF) / &
                      & aux(ipf)%dg(jl)**2 

              aux_ad(ipf)%dg(jl)=aux_ad(ipf)%dg(jl)+transmission_scatt_ir_ad%OPDPS(J,JL) * &
                     & optp%optpicl(ish)%sca(ich,2)                         * &
                      & profiles(IPF)%cloud(Ityp,JL)*raytracing%LTICK(nlevels+1-JL,IPF) 

              profiles_ad(IPF)%cloud(Ityp,JL)=profiles_ad(IPF)%cloud(Ityp,JL)+   &
                    & transmission_scatt_ir_ad%OPDPS(J,JL)* &
                     & (optp%optpicl(ish)%sca(ich,1)                                          + &
                      & optp%optpicl(ish)%sca(ich,2)*aux(ipf)%dg(jl)                          + &
                      & optp%optpicl(ish)%sca(ich,3)/aux(ipf)%dg(jl)                          + &
                      & optp%optpicl(ish)%sca(ich,4)/aux(ipf)%dg(jl)**2)                      * &
                      & raytracing%LTICK(nlevels+1-JL,IPF) 


             raytracing_ad%LTICK(nlevels+1-JL,IPF)=raytracing_ad%LTICK(nlevels+1-JL,IPF) + &
                     & transmission_scatt_ir_ad%OPDPA(J,JL)  *profiles(IPF)%cloud(Ityp,JL)* &
                     & (optp%optpicl(ish)%abs(ich,1)                                          + &
                     & optp%optpicl(ish)%abs(ich,2)*aux(ipf)%dg(jl)                           + &
                     & optp%optpicl(ish)%abs(ich,3)/aux(ipf)%dg(jl)                           + &
                     & optp%optpicl(ish)%abs(ich,4)/aux(ipf)%dg(jl)**2) 

              aux_ad(ipf)%dg(jl)=aux_ad(ipf)%dg(jl)-transmission_scatt_ir_ad%OPDPA(J,JL) * &
                    & optp%optpicl(ish)%abs(ich,4)                         * &
                     & profiles(IPF)%cloud(Ityp,JL)*raytracing%LTICK(nlevels+1-JL,IPF)  * &
                     & 2._jprb/aux(ipf)%dg(jl)**3 

              aux_ad(ipf)%dg(jl)=aux_ad(ipf)%dg(jl)-transmission_scatt_ir_ad%OPDPA(J,JL) * &
                   & optp%optpicl(ish)%abs(ich,3)                         * &
                      & profiles(IPF)%cloud(Ityp,JL)*raytracing%LTICK(nlevels+1-JL,IPF) / &
                      & aux(ipf)%dg(jl)**2 

              aux_ad(ipf)%dg(jl)=aux_ad(ipf)%dg(jl)+transmission_scatt_ir_ad%OPDPA(J,JL) * &
                     & optp%optpicl(ish)%abs(ich,2)                         * &
                      & profiles(IPF)%cloud(Ityp,JL)*raytracing%LTICK(nlevels+1-JL,IPF) 

              profiles_ad(IPF)%cloud(Ityp,JL)=profiles_ad(IPF)%cloud(Ityp,JL)+   &
                    & transmission_scatt_ir_ad%OPDPA(J,JL)* &
                     & (optp%optpicl(ish)%abs(ich,1)                                          + &
                      & optp%optpicl(ish)%abs(ich,2)*aux(ipf)%dg(jl)                          + &
                      & optp%optpicl(ish)%abs(ich,3)/aux(ipf)%dg(jl)                          + &
                      & optp%optpicl(ish)%abs(ich,4)/aux(ipf)%dg(jl)**2)                      * &
                      & raytracing%LTICK(nlevels+1-JL,IPF) 

            endif


!-----------------Average phase function for the downward scattered solar beam------------

              if(profiles(ipf)%addsolar)then
                if(coef%ss_val_chn(ich)==1)then

                  if(ITYP==6_jpim)then

!-----------------If ice clouds are present the phase function for for the current value
!                 of the effective generalized diameter is obtained by linear
!                 interpolation and then the azimuthally averaged value is computed
!-----------------------------------------------------------------------------------------

                      ich1=ich-coef_scatt_ir % fmv_icl_pha_ioff+1
                      do k=1,coef_scatt_ir % fmv_icl_comp
                        if(aux(ipf)%dg(jl)>=coef_scatt_ir %fmv_icl_dg(k,ish).and.            &
                          & aux(ipf)%dg(jl)<=coef_scatt_ir %fmv_icl_dg(k+1,ish))then 

                          deltap(:)=(optp%optpicl(ish)%PHA(ICH1,k+1,:)                   - &
                                                 & optp%optpicl(ish)%PHA(ICH1,k,:)) 

                          DELTAice=(coef_scatt_ir %fmv_icl_dg(k+1,ish)                       - &
                                      & coef_scatt_ir %fmv_icl_dg(k,ish)) 

                          phasice_d(:)=optp%optpicl(ish)%PHA(ICH1,k,:)+deltap(:)         * &
                             & (aux(ipf)%dg(jl)-coef_scatt_ir %fmv_icl_dg(k,ish))/DELTAice 

                         exit
                        endif
                      enddo

!-----------------Average phase function for the downward scattered solar beam------------


                  cosan_icl(1:coef_scatt_ir%fmv_icl_ph)  =                               &
                  & cos(coef_scatt_ir%fmv_icl_ph_val(1:coef_scatt_ir%fmv_icl_ph)*deg2rad) 
                  musat_d= -1/raytracing%pathsat(jl,ipf)
                  musun_d= -1/raytracing%pathsun(jl,ipf)

                    loop4: do k=iend,0,-iang
                      scattangle_d=musat_d*musun_d+sqrt(1-musat_d**2)                  * &
                                 & sqrt(1-musun_d**2) * cos(k*deg2rad) 

                      phasint=phasint+transmission_scatt_ir_ad%azphdo(j,jl)*iang       * &
                                 & deg2rad/(2*pi) 

                      do kk=coef_scatt_ir%fmv_icl_ph-1,1,-1
                        if(scattangle_d>=cosan_iCL(kk+1).and.                            &
                                                  & scattangle_d<=cosan_iCL(kk))then 

                          deltapice_d=(PHAsice_d(KK+1)-PHAsice_d(KK))
                          deltaice=(cosan_icl(kk)-cosan_icl(kk+1))

                          PHAsice(KK)=PHAsice(KK)+phasint

                          DELTAPice_ad=DELTAPice_ad+phasint*(COSAN_icl(KK)-SCATTANGLE_d)/DELTAice

                          SCATTANGLE=SCATTANGLE-phasint*DELTAPice_d/DELTAice

                          phasint=0._jprb

                          PHAsice(KK+1)=PHAsice(KK+1)+deltapice_ad
                          PHAsice(KK)=PHAsice(KK)-deltapice_ad

                          deltapice_ad=0._jprb
                          exit
                        endif
                      enddo

                      if(abs(musat_d)==1._jprb.or.abs(musun_d)==1._JPRB)then
                        musat=musat+scattangle*musun_d
                        musun=musun+scattangle*musat_d
                        scattangle=0._jprb
                      else
                        musat=musat+scattangle*musun_d
                        musun=musun+scattangle*musat_d
                        musat=musat-scattangle*musat_d*sqrt(1-musun_d**2)              * &
                                     & cos(k*deg2rad)/sqrt(1-musat_d**2) 
                        musun=musun-scattangle*musun_d*sqrt(1-musat_d**2)              * &
                                     & cos(k*deg2rad)/sqrt(1-musun_d**2) 
                        scattangle=0._jprb
                      endif

                    enddo loop4

                    raytracing_ad%PATHSAT(JL,ipf)=raytracing_ad%PATHSAT(JL,ipf)      + &
                        & MUSAT/raytracing%PATHSAT(JL,ipf)**2 

                    raytracing_ad%PATHSUN(JL,ipf)=raytracing_ad%PATHSUN(JL,ipf)      + &
                        & MUSUN/raytracing%PATHSUN(JL,ipf)**2 

                    MUSAT=0._jprb
                    MUSUN=0._jprb

                    PHASINT= 0._jprb

!-----------------Average phase function for the upward scattered solar beam--------------

                    cosan_icl(1:coef_scatt_ir%fmv_icl_ph)  =                             &
                    & cos(coef_scatt_ir%fmv_icl_ph_val(1:coef_scatt_ir%fmv_icl_ph)*deg2rad) 

                    musat_d=  1._jprb/raytracing%pathsat(jl,ipf)
                    musun_d= -1._jprb/raytracing%pathsun(jl,ipf)

                    loop3: do k=iend,0,-iang
                      scattangle_d=musat_d*musun_d+sqrt(1-musat_d**2)                  * &
                                 & sqrt(1-musun_d**2) * cos(k*deg2rad) 

                      phasint=phasint+transmission_scatt_ir_ad%AZPHUP(J,JL)*iang       * &
                                 & deg2rad/(2*pi) 

                      do kk=coef_scatt_ir%fmv_icl_ph-1,1,-1
                        if(scattangle_d>=cosan_icl(kk+1).and.                            &
                                                  & scattangle_d<=cosan_icl(kk))then 

                          deltapice_d=(PHAsice_d(KK+1)-PHAsice_d(KK))
                          deltaice=(COSAN_icl(KK)-COSAN_icl(KK+1))

                          PHAsice(KK)=PHAsice(KK)+phasint

                          DELTAPice_ad=DELTAPice_ad+phasint*(COSAN_icl(KK)-SCATTANGLE_d)/DELTAice
                       
                          SCATTANGLE=SCATTANGLE-phasint*DELTAPice_d/DELTAice

                          phasint=0._jprb

                          PHAsice(KK+1)=PHAsice(KK+1)+deltapice_ad

                          PHAsice(KK)=PHAsice(KK)-deltapice_ad

                          deltapice_ad=0._jprb
                          exit
                        endif
                      enddo

                      if(abs(musat_d)==1._jprb.or.abs(musun_d)==1._jprb)then
                        musat=musat+scattangle*musun_d
                        musun=musun+scattangle*musat_d
                        scattangle=0._jprb
                      else
                        musat=musat+scattangle*musun_d
                        musun=musun+scattangle*musat_d
                        musat=musat-scattangle*musat_d*sqrt(1-musun_d**2)              * &
                                     & cos(k*deg2rad)/sqrt(1-musat_d**2) 
                        musun=musun-scattangle*musun_d*sqrt(1-musat_d**2)              * &
                                     & cos(k*deg2rad)/sqrt(1-musun_d**2) 
                        scattangle=0._jprb
                      endif
                    enddo loop3

                    raytracing_ad%PATHSAT(JL,ipf)=raytracing_ad%PATHSAT(JL,ipf)      - &
                        & MUSAT/raytracing%PATHSAT(JL,ipf)**2 
                    raytracing_ad%PATHSUN(JL,ipf)=raytracing_ad%PATHSUN(JL,ipf)      + &
                        & MUSUN/raytracing%PATHSUN(JL,ipf)**2 
                    musat=0._jprb
                    musun=0._jprb
                    phasint= 0._jprb

!-----------------If ice clouds are present the phase function for for the current value
!                 of the effective generalized diameter is obtained by linear
!                 interpolation and then the azimuthally averaged value is computed
!----------------------------------------------------------------------------------------

                    do k=1,coef_scatt_ir % fmv_icl_comp
                      if(aux(ipf)%dg(jl)>=coef_scatt_ir %fmv_icl_dg(k,ish).and.              &
                        & aux(ipf)%dg(jl)<=coef_scatt_ir %fmv_icl_dg(k+1,ish))then 

                        deltap(:)=(optp%optpicl(ish)%PHA(ICH1,k+1,:)                     - &
                                                 & optp%optpicl(ish)%PHA(ICH1,k,:)) 

                        DELTAice=(coef_scatt_ir %fmv_icl_dg(k+1,ish)                         - &
                                      & coef_scatt_ir %fmv_icl_dg(k,ish)) 


                        do kk=1,coef_scatt_ir%fmv_icl_ph
                          aux_ad(ipf)%dg(jl)=aux_ad(ipf)%dg(jl)                        + &
                                & phasice(kk)*deltap(kk)/DELTAice 
                          phasice(kk)=0._jprb
                        enddo
                       exit
                      endif
                    enddo

                  else
!-----------------------------------------------------------------------------------------
!                     Water clouds                                                        
!-----------------------------------------------------------------------------------------

                    ich1=ich-coef_scatt_ir % fmv_wcl_pha_ioff+1

                    cosan_wcl(1:coef_scatt_ir%fmv_wcl_ph)  =                               &
                    & cos(coef_scatt_ir%fmv_wcl_ph_val(1:coef_scatt_ir%fmv_wcl_ph)*deg2rad) 
                    musat_d= -1/raytracing%pathsat(jl,ipf)
                    musun_d= -1/raytracing%pathsun(jl,ipf)

                      loop6: do k=iend,0,-iang
                        scattangle_d=musat_d*musun_d+sqrt(1-musat_d**2)                  * &
                                   & sqrt(1-musun_d**2) * cos(k*deg2rad) 

                        phasint=phasint+transmission_scatt_ir_ad%azphdo(j,jl)*iang       * &
                                   & deg2rad/(2*pi) 

                        do kk=coef_scatt_ir%fmv_wcl_ph-1,1,-1
                          if(scattangle_d>=cosan_WCL(kk+1).and.                            &
                                                  & scattangle_d<=cosan_WCL(kk))then 

                            deltapwcl_d=(optp%optpwcl(ityp)%pha(ich1,1,kk+1)                  - &
                                                & optp%optpwcl(ityp)%pha(ich1,1,kk)) 
                            deltawcl=(cosan_wcl(kk)-cosan_wcl(kk+1))

                            scattangle=scattangle-phasint*deltapwcl_d/deltawcl
 
                            phasint=0._jprb
                            exit
                          endif
                        enddo

                        if(abs(musat_d)==1._jprb.or.abs(musun_d)==1._JPRB)then
                          musat=musat+scattangle*musun_d
                          musun=musun+scattangle*musat_d
                          scattangle=0._jprb
                        else
                          musat=musat+scattangle*musun_d
                          musun=musun+scattangle*musat_d
                          musat=musat-scattangle*musat_d*sqrt(1-musun_d**2)              * &
                                     & cos(k*deg2rad)/sqrt(1-musat_d**2) 
                          musun=musun-scattangle*musun_d*sqrt(1-musat_d**2)              * &
                                     & cos(k*deg2rad)/sqrt(1-musun_d**2) 
                          scattangle=0._jprb
                        endif

                      enddo loop6

                      raytracing_ad%PATHSAT(JL,ipf)=raytracing_ad%PATHSAT(JL,ipf)      + &
                          & MUSAT/raytracing%PATHSAT(JL,ipf)**2 
 
                      raytracing_ad%PATHSUN(JL,ipf)=raytracing_ad%PATHSUN(JL,ipf)      + &
                          & MUSUN/raytracing%PATHSUN(JL,ipf)**2 

                      MUSAT=0._jprb
                      MUSUN=0._jprb

                      PHASINT= 0._jprb


!---------------------Average phase function for the upward scattered solar beam--------------

                      cosan_wcl(1:coef_scatt_ir%fmv_wcl_ph)  =                             &
                      & cos(coef_scatt_ir%fmv_wcl_ph_val(1:coef_scatt_ir%fmv_wcl_ph)*deg2rad) 

                      musat_d=  1._jprb/raytracing%pathsat(jl,ipf)
                      musun_d= -1._jprb/raytracing%pathsun(jl,ipf)

                      loop5: do k=iend,0,-iang
                        scattangle_d=musat_d*musun_d+sqrt(1-musat_d**2)                  * &
                                 & sqrt(1-musun_d**2) * cos(k*deg2rad) 

                        phasint=phasint+transmission_scatt_ir_ad%AZPHUP(J,JL)*iang       * &
                                 & deg2rad/(2*pi) 

                        do kk=coef_scatt_ir%fmv_wcl_ph-1,1,-1
                          if(scattangle_d>=cosan_wcl(kk+1).and.                            &
                                                  & scattangle_d<=cosan_wcl(kk))then 

                            deltapwcl_d=(optp%optpwcl(ityp)%PHA(ICH1,1,KK+1)                    - &
                                                & optp%optpwcl(ityp)%PHA(ICH1,1,KK)) 
                            deltawcl=(COSAN_wcl(KK)-COSAN_wcl(KK+1))

                            scattangle=scattangle-phasint*deltapwcl_d/deltawcl
                            phasint=0._jprb
                            exit
                          endif
                        enddo

                        if(abs(musat_d)==1._jprb.or.abs(musun_d)==1._jprb)then
                          musat=musat+scattangle*musun_d
                          musun=musun+scattangle*musat_d
                          scattangle=0._jprb
                        else
                          musat=musat+scattangle*musun_d
                          musun=musun+scattangle*musat_d
                          musat=musat-scattangle*musat_d*sqrt(1-musun_d**2)              * &
                                     & cos(k*deg2rad)/sqrt(1-musat_d**2) 
                          musun=musun-scattangle*musun_d*sqrt(1-musat_d**2)              * &
                                     & cos(k*deg2rad)/sqrt(1-musun_d**2) 
                          scattangle=0._jprb
                        endif
                      enddo loop5

                      raytracing_ad%PATHSAT(JL,ipf)=raytracing_ad%PATHSAT(JL,ipf)      - &
                        & MUSAT/raytracing%PATHSAT(JL,ipf)**2 
                      raytracing_ad%PATHSUN(JL,ipf)=raytracing_ad%PATHSUN(JL,ipf)      + &
                        & MUSUN/raytracing%PATHSUN(JL,ipf)**2 
                      musat=0._jprb
                      musun=0._jprb
                      phasint= 0._jprb

                  endif
                endif
              endif
              
            endif

            transmission_scatt_ir_ad%azphup(j,jl)  =0._jprb
            transmission_scatt_ir_ad%azphdo(j,jl)  =0._jprb
            transmission_scatt_ir_ad%OPDPA(j,jl)   =0._jprb
            transmission_scatt_ir_ad%OPDPS(j,jl)   =0._jprb
            transmission_scatt_ir_ad%GPAR(j,jl)    =0._jprb
!            transmission_scatt_ir_ad%OPDPAAER(j,jl)=0._jprb
!            transmission_scatt_ir_ad%OPDPSAER(j,jl)=0._jprb
!            transmission_scatt_ir_ad%GPARAER(j,jl) =0._jprb
          enddo

        enddo
      endif

!-------------------------------------------------------------------------------
!         1.   CALCULATE OPTICAL DEPTHS OF AEROSOLS 
!-------------------------------------------------------------------------------

      if(addaerosl)then
        DO J=nchannels,1,-1
        ich = channels(J)
        ipf = lprofiles(J)

!---------Compute final values for optical parameters-------------------------------------
          DO JL=nlevels,1,-1

            if(profiles(ipf)%addsolar)then
              if(coef%ss_val_chn(ich)==1)then

                transmission_scatt_ir_ad%OPDPAERLA(J,JL)=                                &
                        & transmission_scatt_ir_ad%OPDPAERLA(J,JL)                       + &
                        & OPDPAERLSUN(J,JL)                                              * &
                        & (raytracing%PATHSUN(JL,ipf)+raytracing%PATHSAT(JL,ipf))      * &
                        & coef%ff_gam(ich)  

                raytracing_ad%PATHSAT(JL,ipf)=raytracing_ad%PATHSAT(JL,ipf)          + &
                        & OPDPAERLSUN(J,JL)                                              * &
                        & transmission_scatt_ir%OPDPAERLA(J,JL)*coef%ff_gam(ich) 

                raytracing_ad%PATHSUN(JL,ipf)=raytracing_ad%PATHSUN(JL,ipf)          + &
                        & OPDPAERLSUN(J,JL)                                              * &
                        & transmission_scatt_ir%OPDPAERLA(J,JL)*coef%ff_gam(ich) 
              endif
            endif

            transmission_scatt_ir_ad%OPDPAERLA(J,JL)=                                    &
                        & transmission_scatt_ir_ad%OPDPAERLA(J,JL)                       + &
                        & OPDPAERL(J,JL)*raytracing%PATHSAT(JL,ipf)                     * &
                        & coef%ff_gam(ich) 

            raytracing_ad%PATHSAT(JL,ipf)=raytracing_ad%PATHSAT(JL,ipf)              + &
                        & OPDPAERL(J,JL)*transmission_scatt_ir%OPDPAERLA(J,JL)           * &
                        & coef%ff_gam(ich) 
 
            transmission_scatt_ir_ad%OPDPAAER(J,JL)=                                     &
                        & transmission_scatt_ir_ad%OPDPAAER(J,JL)                        + &
                        & transmission_scatt_ir_ad%OPDPAERLA(J,JL) 

            transmission_scatt_ir_ad%OPDPSAER(J,JL)=                                     &
                        & transmission_scatt_ir_ad%OPDPSAER(J,JL)                        + &
                        & transmission_scatt_ir_ad%OPDPAERLA(J,JL)                       * &
                        & transmission_scatt_ir%GPARAER (J,JL) 

            transmission_scatt_ir_ad%GPARAER (J,JL)=                                     &
                        & transmission_scatt_ir_ad%GPARAER (J,JL)                        + &
                        & transmission_scatt_ir_ad%OPDPAERLA(J,JL)                       * &
                        & transmission_scatt_ir%OPDPSAER(J,JL) 

            IF(transmission_scatt_ir%opdpsaer(j,jl)/=0._jprb)THEN
              IF(profiles(IPF)%addsolar)THEN
                if(coef%ss_val_chn(ich)==1)then

                  transmission_scatt_ir_ad%AZPHAERDO(J,JL)=                              &
                        & transmission_scatt_ir_ad%AZPHAERDO(J,JL)                       + &
                        & transmission_scatt_ir_ad%AZPHAERDOA(J,JL)                      / &
                        & transmission_scatt_ir%OPDPSAER(J,JL) 

                  transmission_scatt_ir_ad%OPDPSAER(J,JL) =                              &
                        & transmission_scatt_ir_ad%OPDPSAER(J,JL)                        - &
                        & transmission_scatt_ir_ad%AZPHAERDOA(J,JL)                      * &
                        & transmission_scatt_ir%AZPHAERDO(J,JL)                          / &
                        & transmission_scatt_ir%OPDPSAER(J,JL)**2 

                  transmission_scatt_ir_ad%AZPHAERUP(J,JL)=                              &
                        & transmission_scatt_ir_ad%AZPHAERUP(J,JL)                       + &
                        & transmission_scatt_ir_ad%AZPHAERUPA(J,JL)                      / &
                        & transmission_scatt_ir%OPDPSAER(J,JL) 

                  transmission_scatt_ir_ad%OPDPSAER(J,JL) =                              &
                        & transmission_scatt_ir_ad%OPDPSAER(J,JL)                        - &
                        & transmission_scatt_ir_ad%AZPHAERUPA(J,JL)                      * &
                        & transmission_scatt_ir%AZPHAERUP(J,JL)                          / &
                        & transmission_scatt_ir%OPDPSAER(J,JL)**2 
                endif
              endif

              transmission_scatt_ir_ad%GPARAERA (J,JL)=                                  &
                        & transmission_scatt_ir_ad%GPARAERA (J,JL)                       + &
                        & transmission_scatt_ir_ad%GPARAER (J,JL)                        / &
                        & transmission_scatt_ir%OPDPSAER(J,JL) 

              transmission_scatt_ir_ad%OPDPSAER(J,JL)=                                   &
                        & transmission_scatt_ir_ad%OPDPSAER(J,JL)                        - &
                        & transmission_scatt_ir_ad%GPARAER (J,JL)                        * &
                        & transmission_scatt_ir%GPARAERA (J,JL)                          / &
                        & transmission_scatt_ir%OPDPSAER(J,JL)**2 
            endif
          enddo


 
          do JL=nlevels,1,-1
            do I=aux(ipf)%iaernum(jl),1,-1
              iae=aux(ipf)%iaertyp(i,jl)


!-------------Repeat direct calculations--------------------------------------------------

              if(coef_scatt_ir%fmv_aer_rh(iae)/=1)then
                do k=1,coef_scatt_ir % fmv_aer_rh(iae)-1
                  if(aux(ipf)%relhum(jl)>=optp%optpaer(iae)% fmv_aer_rh_val(k).and.      &
                     & aux(ipf)%relhum(jl)<=optp%optpaer(iae)% fmv_aer_rh_val(k+1))then 

                    delth=(optp%optpaer(iae)% fmv_aer_rh_val(K+1)                      - &
                           & optp%optpaer(iae)% fmv_aer_rh_val(K)) 
                    afac=(optp%optpaer(iae)%abs(ich,k+1)                               - &
                          & optp%optpaer(iae)%abs(ich,k) )/delth 
                    sfac=(optp%optpaer(iae)%sca(ich,k+1)                               - &
                          & optp%optpaer(iae)%sca(ich,k) )/delth 
!                    EFAC=(EXTC(ICH,IAE,K+1)-EXTC(ICH,IAE,K))/DELTH
                    gfac=(optp%optpaer(iae)%bpr(ich,k+1)                               - &
                          & optp%optpaer(iae)%bpr(ich,k) )/delth 

                    frach_d=(aux(ipf)%relhum(jl)-optp%optpaer(iae)% fmv_aer_rh_val(k))
                    absch_d=optp%optpaer(iae)%abs(ich,k)+afac*frach_d
                    scach_d=optp%optpaer(iae)%sca(ich,k)+sfac*frach_d
!                    EXTCH_D=EXTC(ICH,IAE,K)+EFAC*FRACH_D
                    bparh_d=optp%optpaer(iae)%bpr(ich,k)+gfac*frach_d

                      if(profiles(ipf)%addsolar)then
                        if(coef%ss_val_chn(ich)==1)then
                          ich1=ich-coef_scatt_ir % fmv_aer_pha_ioff+1
                          pfac(1:coef_scatt_ir%fmv_aer_ph)=                              &
                            & (optp%optpaer(iae)%pha(ich1,K+1,1:coef_scatt_ir%fmv_aer_ph)- &
                             & optp%optpaer(iae)%pha(ICH1,K,1:coef_scatt_ir%fmv_aer_ph)) / &
                             & delth 

                          phash_d(1:coef_scatt_ir%fmv_aer_ph)=                           &
                             & optp%optpaer(iae)%pha(ICH1,K,1:coef_scatt_ir%fmv_aer_ph)  + &
                                             & pfac(1:coef_scatt_ir%fmv_aer_ph)*frach_d 
                        endif
                      endif
                    exit
                  endif
                enddo
              else
                absch_d=optp%optpaer(iae)%abs(ich,1)
                scach_d=optp%optpaer(iae)%sca(ich,1)
!!                extch_d=extc(ich,iae,1)
                bparh_d=optp%optpaer(iae)%bpr(ich,1)

                  if(profiles(ipf)%addsolar)then
                    if(coef%ss_val_chn(ich)==1)then
                      ich1=ich-coef_scatt_ir % fmv_aer_pha_ioff+1
                      phash_d(1:coef_scatt_ir%fmv_aer_ph)=                               &
                              & optp%optpaer(iae)%pha(ich1,1,1:coef_scatt_ir%fmv_aer_ph) 
                    endif
                  endif
              endif
!-----------------------------------------------------------------------------------------


              if(profiles(ipf)%addsolar)then
                if(coef%ss_val_chn(ich)==1)then
                  ich1=ich-coef_scatt_ir % fmv_aer_pha_ioff+1

!-----------------Average phase function for the downward scattered solar beam------------

                  cosan_aer(1:coef_scatt_ir%fmv_aer_ph)  =                               &
                     & cos(coef_scatt_ir%fmv_aer_ph_val(1:coef_scatt_ir%fmv_aer_ph)*deg2rad) 

                  musat_d         = -1/raytracing%PATHSAT(JL,ipf)
                  musun_d         = -1/raytracing%PATHSUN(JL,ipf)

                  profiles_ad(ipf)%aerosols(IAE,JL)=profiles_ad(ipf)%aerosols(IAE,JL)  + &
                               & transmission_scatt_ir_ad%AZPHAERDO(J,JL)                * &
                               & transmission_scatt_ir%PHASINTDOREF(J,JL,I)*SCACH_D      * &
                               & raytracing%LTICK(nlevels+1-JL,ipf) 

                  PHASINT=PHASINT+transmission_scatt_ir_ad%AZPHAERDO(J,JL)             * &
                               & profiles(ipf)%aerosols(IAE,JL)                          * &
                               & SCACH_D*raytracing%LTICK(nlevels+1-JL,ipf) 

                  SCACH=SCACH+transmission_scatt_ir_ad%AZPHAERDO(J,JL)                 * &
                               & profiles(ipf)%aerosols(IAE,JL)                          * &
                               & transmission_scatt_ir%PHASINTDOREF(J,JL,I)              * &
                               & raytracing%LTICK(nlevels+1-JL,ipf) 

                  raytracing_ad%ltick(nlevels+1-JL,ipf)=                                &
                               & raytracing_ad%ltick(nlevels+1-JL,ipf)                  + &
                               & transmission_scatt_ir_ad%AZPHAERDO(J,JL)                * &
                               & SCACH_D*profiles(ipf)%aerosols(IAE,JL)                  * &
                               & transmission_scatt_ir%PHASINTDOREF(J,JL,I) 

                  loop2: do K=iend,0,-iang
                    scattangle_d=musat_d*musun_d+sqrt(1-musat_d**2)                    * &
                                 & sqrt(1-musun_d**2) *cos(k*deg2rad) 

                    phdo=phdo+phasint*iang*deg2rad/(2*pi)

                    do kk=coef_scatt_ir%fmv_aer_ph-1,1,-1
                      if(scattangle_d>=cosan_aer(kk+1).and.                              &
                                                  & scattangle_d<=cosan_aer(kk))then 

                        deltaaer=(cosan_aer(kk)-cosan_aer(kk+1))
                        deltapaer_d=(phash_d(kk+1)-phash_d(kk))

                        phash(kk) =phash(kk)+phdo
                        deltapaer_ad    =deltapaer_ad+phdo*(cosan_aer(kk)-scattangle_d)/deltaaer
                        scattangle=scattangle-phdo*deltapaer_d/deltaaer
                        phdo=0._jprb

                        phash  (kk+1)=phash  (kk+1)+deltapaer_Ad
                        phash  (kk)  =phash  (kk)  -deltapaer_ad
                        deltapaer_ad=0._jprb
                        exit
                      endif
                    enddo

                    if(abs(musat_d)==1._jprb.or.abs(musun_d)==1._jprb)then
                      musat=musat+scattangle*musun_d
                      musun=musun+scattangle*musat_d
                      scattangle=0._jprb
                    else
                      musat=musat+scattangle*musun_d
                      musun=musun+scattangle*musat_d
                      musat=musat-scattangle*musat_d*sqrt(1-musun_d**2)                * &
                                     & cos(k*deg2rad)/sqrt(1-musat_d**2) 
                      musun=musun-scattangle*musun_d*sqrt(1-musat_d**2)                * &
                                     & cos(k*deg2rad)/sqrt(1-musun_d**2) 
                      scattangle=0
                    endif
                    
                  enddo loop2

                  raytracing_ad%PATHSUN(JL,ipf)=raytracing_ad%PATHSUN(JL,ipf)        + &
                     & MUSUN/raytracing%PATHSUN(JL,ipf)**2 

                  raytracing_ad%PATHSAT(JL,ipf)=raytracing_ad%PATHSAT(JL,ipf)        + &
                     & MUSAT/raytracing%PATHSAT(JL,ipf)**2 
                  MUSAT  =0._jprb
                  MUSUN  =0._jprb
                  PHASINT=0._jprb

!-------------Average phase function for the upward scattered solar beam------------------

                  cosan_aer(1:coef_scatt_ir%fmv_aer_ph)  =                               &
                    & cos(coef_scatt_ir%fmv_aer_ph_val(1:coef_scatt_ir%fmv_aer_ph)*deg2rad) 

                  musat_d         =  1._jprb/raytracing%pathsat(jl,ipf)
                  musun_d         = -1._jprb/raytracing%pathsun(jl,ipf)
 
                  profiles_ad(ipf)%aerosols(IAE,JL)=profiles_ad(ipf)%aerosols(IAE,JL)  + &
                               & transmission_scatt_ir_ad%AZPHAERUP(J,JL)                * &
                               & transmission_scatt_ir%PHASINTUPREF(J,JL,I)              * &
                               & SCACH_D*raytracing%LTICK(nlevels+1-JL,ipf) 

                  PHASINT=PHASINT+transmission_scatt_ir_ad%AZPHAERUP(J,JL)             * &
                               & profiles(ipf)%aerosols(IAE,JL)                          * &
                               & SCACH_D*raytracing%LTICK(nlevels+1-JL,ipf) 

                  SCACH=SCACH+transmission_scatt_ir_ad%AZPHAERUP(J,JL)                 * &
                               & profiles(ipf)%aerosols(IAE,JL)                           * &
                               & transmission_scatt_ir%PHASINTUPREF(J,JL,I)              * &
                               & raytracing%LTICK(nlevels+1-JL,ipf) 

                  raytracing_ad%LTICK(nlevels+1-JL,ipf)=                                &
                               & raytracing_ad%LTICK(nlevels+1-JL,ipf)                  + &
                               & transmission_scatt_ir_ad%AZPHAERUP(J,JL)*SCACH_D        * &
                               & profiles(ipf)%aerosols(IAE,JL)                          * &
                               & transmission_scatt_ir%PHASINTUPREF(J,JL,I) 


                  loop1: do k=iend,0,-iang
                    scattangle_d=musat_d*musun_d+sqrt(1-musat_d**2)                    * &
                                 & sqrt(1-musun_d**2) *cos(k*deg2rad) 

                    phup=phup+phasint*iang*deg2rad/(2*pi)

                      do kk=coef_scatt_ir%fmv_aer_ph-1,1,-1
                        if(scattangle_d>=cosan_aer(kk+1).and.                            &
                                                & scattangle_d<=cosan_aer(kk))then 

                          deltaaer=(cosan_aer(kk)-cosan_aer(kk+1))
                          deltapaer_d=(phash_d(kk+1)-phash_d(kk))

                          phash(kk) =phash(kk)+phup
                          deltapaer_ad    =deltapaer_ad+phup*(cosan_aer(kk)-scattangle_d)/deltaaer
                          scattangle=scattangle-phup*deltapaer_d/deltaaer
                          phup=0._jprb

                          phash  (kk+1)=phash  (kk+1)+deltapaer_ad
                          phash  (kk)  =phash  (kk)  -deltapaer_ad
                          deltapaer_ad=0._jprb
                          exit
                        endif
                      enddo

                      if(abs(musat_d)==1._jprb.or.abs(musun_d)==1._jprb)then
                        musat=musat+scattangle*musun_d
                        musun=musun+scattangle*musat_d
                        scattangle=0._jprb
                      else
                        musat=musat+scattangle*musun_d
                        musun=musun+scattangle*musat_d
                        musat=musat-scattangle*musat_d*sqrt(1-musun_d**2)              * &
                                     & cos(k*deg2rad)/sqrt(1-musat_d**2) 
                        musun=musun-scattangle*musun_d*sqrt(1-musat_d**2)              * &
                                     & cos(k*deg2rad)/sqrt(1-musun_d**2) 
                       scattangle=0._jprb
                     endif
                   enddo loop1

                   raytracing_ad%PATHSAT(JL,ipf)=raytracing_ad%PATHSAT(JL,ipf)       - &
                        & MUSAT/raytracing%PATHSAT(JL,ipf)**2 

                   raytracing_ad%PATHSUN(JL,ipf)=raytracing_ad%PATHSUN(JL,ipf)       + &
                        & MUSUN/raytracing%PATHSUN(JL,ipf)**2 

                   musat=0._jprb
                   musun=0._jprb
                   phasint= 0._jprb

                endif
              endif

!-----------------------------------------------------------------------------------------


              if(i==1)then
                profiles_ad(ipf)%aerosols(iae,jl)=profiles_ad(ipf)%aerosols(iae,jl)    + &
                                  & transmission_scatt_ir_ad%GPARAERA (J,JL)*SCACH_D     * &
                                  & BPARH_D*raytracing%ltick(nlevels+1-jl,ipf) 

                SCACH=SCACH+transmission_scatt_ir_ad%GPARAERA (J,JL)                   * &
                                  & profiles(ipf)%aerosols(iae,jl)                       * &
                                  & raytracing%ltick(nlevels+1-jl,ipf)*BPARH_D 
  
                raytracing_ad%ltick(nlevels+1-jl,ipf)=                                  &
                                  & raytracing_ad%ltick(nlevels+1-jl,ipf)               + &
                                  & transmission_scatt_ir_ad%GPARAERA (J,JL)*SCACH_D     * &
                                  & profiles(ipf)%aerosols(iae,jl)*BPARH_D 
 
                BPARH=BPARH+transmission_scatt_ir_ad%GPARAERA (J,JL)                   * &
                                  & profiles(ipf)%aerosols(iae,jl)                       * &
                                  & raytracing%ltick(nlevels+1-jl,ipf)*SCACH_D 


                profiles_ad(ipf)%aerosols(iae,jl)= profiles_ad(ipf)%aerosols(iae,jl)   + &
                                  & transmission_scatt_ir_ad%OPDPSAER(J,JL)*SCACH_D      * &
                                  & raytracing%ltick(nlevels+1-jl,ipf) 

                SCACH=SCACH+transmission_scatt_ir_ad%OPDPSAER(J,JL)                    * &
                                  & profiles(ipf)%aerosols(iae,jl)                       * &
                                  & raytracing%ltick(nlevels+1-jl,ipf) 

                raytracing_ad%ltick(nlevels+1-jl,ipf)=                                  &
                                  & raytracing_ad%ltick(nlevels+1-jl,ipf)               + &
                                  & transmission_scatt_ir_ad%OPDPSAER(J,JL)*SCACH_D      * &
                                  & profiles(ipf)%aerosols(iae,jl) 


                profiles_ad(ipf)%aerosols(iae,jl)=profiles_ad(ipf)%aerosols(iae,jl)    + &
                                  & transmission_scatt_ir_ad%OPDPAAER(J,JL)*ABSCH_D      * &
                                  & raytracing%ltick(nlevels+1-jl,ipf) 

                ABSCH=ABSCH+transmission_scatt_ir_ad%OPDPAAER(J,JL)                    * &
                                  & profiles(ipf)%aerosols(iae,jl)                       * &
                                  & raytracing%ltick(nlevels+1-jl,ipf) 

                raytracing_ad%ltick(nlevels+1-jl,ipf)=                                  &
                                  & raytracing_ad%ltick(nlevels+1-jl,ipf)               + &
                                  & transmission_scatt_ir_ad%OPDPAAER(J,JL)*ABSCH_D      * &
                                  & profiles(ipf)%aerosols(iae,jl) 
              else

                profiles_ad(ipf)%aerosols(iae,jl)=profiles_ad(ipf)%aerosols(iae,jl)    + &
                                  & transmission_scatt_ir_ad%GPARAERA (J,JL)*SCACH_D     * &
                                  & BPARH_D*raytracing%ltick(nlevels+1-jl,ipf) 

                SCACH=SCACH+transmission_scatt_ir_ad%GPARAERA (J,JL)                   * &
                                  & profiles(ipf)%aerosols(iae,jl)                       * &
                                  & raytracing%ltick(nlevels+1-jl,ipf)*BPARH_D 

                raytracing_ad%ltick(nlevels+1-jl,ipf)=                                  &
                                  & raytracing_ad%ltick(nlevels+1-jl,ipf)               + &
                                  & transmission_scatt_ir_ad%GPARAERA (J,JL)*SCACH_D     * &
                                  & profiles(ipf)%aerosols(iae,jl)*BPARH_D 

                BPARH=BPARH+transmission_scatt_ir_ad%GPARAERA (J,JL)                   * &
                                  & profiles(ipf)%aerosols(iae,jl)                       * &
                                  & raytracing%ltick(nlevels+1-jl,ipf)*SCACH_D 



                profiles_ad(ipf)%aerosols(iae,jl)= profiles_ad(ipf)%aerosols(iae,jl)   + &
                                  & transmission_scatt_ir_ad%OPDPSAER(J,JL)*SCACH_D      * &
                                  & raytracing%ltick(nlevels+1-jl,ipf) 

                SCACH=SCACH+transmission_scatt_ir_ad%OPDPSAER(J,JL)                    * &
                                  & profiles(ipf)%aerosols(iae,jl)                       * &
                                  & raytracing%ltick(nlevels+1-jl,ipf) 


                raytracing_ad%ltick(nlevels+1-jl,ipf)=                                  &
                                  & raytracing_ad%ltick(nlevels+1-jl,ipf)               + &
                                  & transmission_scatt_ir_ad%OPDPSAER(J,JL)*SCACH_D      * &
                                  & profiles(ipf)%aerosols(iae,jl) 




                profiles_ad(ipf)%aerosols(iae,jl)=profiles_ad(ipf)%aerosols(iae,jl)    + &
                                  & transmission_scatt_ir_ad%OPDPAAER(J,JL)*ABSCH_D      * &
                                  & raytracing%ltick(nlevels+1-jl,ipf) 

                ABSCH=ABSCH+transmission_scatt_ir_ad%OPDPAAER(J,JL)                    * &
                                  & profiles(ipf)%aerosols(iae,jl)                       * &
                                  & raytracing%ltick(nlevels+1-jl,ipf) 

                raytracing_ad%ltick(nlevels+1-jl,ipf)=                                  &
                                  & raytracing_ad%ltick(nlevels+1-jl,ipf)               + &
                                  & transmission_scatt_ir_ad%OPDPAAER(J,JL)*ABSCH_D      * &
                                  & profiles(ipf)%aerosols(iae,jl) 


              endif


              IF(coef_scatt_ir%fmv_aer_rh(iae)/=1_jpim)THEN

!---------------Interpolate scattering parameters to actual value of relative--
!               humidity.

                do k=coef_scatt_ir % fmv_aer_rh(iae)-1,1,-1

                  if(aux(ipf)%relhum(jl)>=optp%optpaer(iae)% fmv_aer_rh_val(k).and.      &
                     & aux(ipf)%relhum(jl)<=optp%optpaer(iae)% fmv_aer_rh_val(k+1))then 

                    delth=(optp%optpaer(iae)% fmv_aer_rh_val(K+1)                      - &
                           & optp%optpaer(iae)% fmv_aer_rh_val(K)) 


                    afac=(optp%optpaer(iae)%abs(ich,k+1)                               - &
                          & optp%optpaer(iae)%abs(ich,k) )/delth 
                    sfac=(optp%optpaer(iae)%sca(ich,k+1)                               - &
                          & optp%optpaer(iae)%sca(ich,k) )/delth 
!!                    efac=(EXTC(ICH,IAE,K+1)-EXTC(ICH,IAE,K))/delth
                    gfac=(optp%optpaer(iae)%bpr(ich,k+1)                               - &
                          & optp%optpaer(iae)%bpr(ich,k) )/delth 

                      if(profiles(ipf)%addsolar)then
                        if(coef%ss_val_chn(ich)==1)then
                          ich1=ich-coef_scatt_ir % fmv_aer_pha_ioff+1
                           pfac(1:coef_scatt_ir%fmv_aer_ph)=                              &
                            & (optp%optpaer(iae)%pha(ich1,K+1,1:coef_scatt_ir%fmv_aer_ph)- &
                             & optp%optpaer(iae)%pha(ICH1,K,1:coef_scatt_ir%fmv_aer_ph)) / &
                             & delth 
                           do kk=coef_scatt_ir%fmv_aer_ph,1,-1
                             frach=frach+phash(kk)*pfac(kk)
                             phash(kk)=0._jprb
                           enddo
                        endif
                      endif

                    frach=frach+bparh*gfac

!                    frach=frach+extch*efac
                    frach=frach+scach*sfac
                    frach=frach+absch*afac

                    absch=0._jprb
                    scach=0._jprb
                    extch=0._jprb
                    bparh=0._jprb

                    aux_ad(ipf)%relhum(jl)=aux_ad(ipf)%relhum(jl)+frach
                    frach=0._jprb

                    exit
                  endif
                enddo

              else

                if(profiles(ipf)%addsolar)then
                  if(coef%ss_val_chn(ich)==1)then
                    ich1=ich-coef_scatt_ir % fmv_aer_pha_ioff+1
                    phash(1:coef_scatt_ir%fmv_aer_ph)=0._jprb
                  endif
                endif

                absch=0._jprb
                scach=0._jprb
                extch=0._jprb
                bparh=0._jprb
        
              endif
            enddo
          enddo
        enddo
      endif

      if(addaerosl.or.addclouds)then
        transmission_scatt_ir_ad%OPDPAAER  (:,:)  =0._jprb
        transmission_scatt_ir_ad%OPDPSAER  (:,:)  =0._jprb
        transmission_scatt_ir_ad%OPDPA     (:,:)  =0._jprb
        transmission_scatt_ir_ad%OPDPS     (:,:)  =0._jprb
        transmission_scatt_ir_ad%GPARAER   (:,:)  =0._jprb
        transmission_scatt_ir_ad%GPAR      (:,:)  =0._jprb
        transmission_scatt_ir_ad%OPDPAERLA (:,:)  =0._jprb
        transmission_scatt_ir_ad%GPARAERA  (:,:)  =0._jprb
        transmission_scatt_ir_ad%azphaerup (:,:)  =0._jprb
        transmission_scatt_ir_ad%azphaerupa(:,:)  =0._jprb
        transmission_scatt_ir_ad%azphaerdo (:,:)  =0._jprb
        transmission_scatt_ir_ad%azphaerdoa(:,:)  =0._jprb
      endif

!-----Compute relative humidity-----------------------------------------------------------

      if(addaerosl)then
        do j=1,nprofiles
          do jl=nlevels,1,-1

            IF(aux(j)%RELHUMREF (JL)>99._jprb)THEN
               aux_ad(j)%RELHUM(JL)=0._jprb
             ENDIF

            ircld_ad%wmixave(JL,j)=ircld_ad%wmixave(JL,j)+aux_ad(j)%RELHUM(JL)       * &
                        & 100._jprb*1e-6_jprb*0.622_jprb*ircld%xpresave(jl,j)         / &
                        & (ircld%PPV(JL,j)*(0.622_jprb+ircld%wmixave(JL,j)*1e-6_jprb*0.622_jprb)) 

            ircld_ad%wmixave(JL,j)=ircld_ad%wmixave(JL,j)-aux_ad(j)%RELHUM(JL)       * &
                        & 100._jprb*(1e-6_jprb*0.622_jprb)**2*ircld%xpresave(jl,j)    * &
                        & ircld%wmixave(JL,j)*ircld%PPV(JL,j)                          / &
                        & (ircld%PPV(JL,j)*(0.622_jprb+ircld%wmixave(JL,j)*1e-6_jprb*0.622_jprb))**2 

            ircld_ad%PPV(JL,j)=ircld_ad%PPV(JL,j)-aux_ad(j)%RELHUM(JL)*100._jprb       * &
                        & ircld%wmixave(JL,j)*1e-6_jprb*0.622_jprb*ircld%xpresave(jl,j)* &
                        & (0.622_jprb+ircld%wmixave(JL,j)*1e-6_jprb*0.622_jprb)         / &
                        & (ircld%PPV(JL,j)*(0.622_jprb+ircld%wmixave(JL,j)*1e-6_jprb*0.622_jprb))**2 

!---------Compute vater vapour partial pressure-------------------------------------------

            ircld_ad%PPV(JL,j)=ircld_ad%PPV(JL,j)/100._jprb

            IF(ircld%TAVE(JL,j)>T00)THEN
              ircld_ad%ESW(JL,j) = ircld_ad%ESW(JL,j)+ircld_ad%PPV(JL,j)
            ELSEIF(ircld%TAVE(JL,j)>TI.AND.ircld%TAVE(JL,j)<=T00)then
              ircld_ad%ESI(JL,j) = ircld_ad%ESI(JL,j)+ircld_ad%PPV(JL,j)
              ircld_ad%ESW(JL,j) = ircld_ad%ESW(JL,j)+ircld_ad%PPV(JL,j)            * &
                         & ((ircld%TAVE(JL,j)-TI)/(T00-TI))**2 
              ircld_ad%ESI(JL,j) = ircld_ad%ESI(JL,j)-ircld_ad%PPV(JL,j)            * &
                         & ((ircld%TAVE(JL,j)-TI)/(T00-TI))**2 
              ircld_ad%TAVE(JL,j)= ircld_ad%TAVE(JL,j)+ircld_ad%PPV(JL,j)           * &
                         & (ircld%ESW(JL,j)-ircld%ESI(JL,j))*2                         * &
                         & ((ircld%TAVE(JL,j)-TI)/(T00-TI)**2) 
            ELSEIF(ircld%TAVE(JL,j)<=TI)THEN
              ircld_ad%ESI(JL,j) = ircld_ad%ESI(JL,j)+ircld_ad%PPV(JL,j)
            ENDIF

            ircld_ad%TAVE(JL,j)  = ircld_ad%TAVE(JL,j)+ircld_ad%ESW(JL,j)           * &
                         & ircld%ESW(JL,j)*17.502_jprb*(T00-32.19_jprb)                      / &
                         & (ircld%TAVE(JL,j)-32.19_jprb)**2 
            ircld_ad%TAVE(JL,j)  = ircld_ad%TAVE(JL,j)+ircld_ad%ESI(JL,j)           * &
                         & ircld%ESI(JL,j)*22.587_jprb*(T00+0.7_jprb  )                      / &
                         & (ircld%TAVE(JL,j)+0.7_jprb  )**2 

!-----------------------------------------------------------------------------------------



            if(jl==1)then
              profiles_ad(j)%q(jl)  =profiles_ad(j)%q(jl)  + ircld_ad%wmixave(jl,j)
              profiles_ad(j)%t(jl)  =profiles_ad(j)%t(jl)  + ircld_ad%tave   (jl,j)
            else
              profiles_ad(j)%q(jl-1)=profiles_ad(j)%q(jl-1)+ ircld_ad%wmixave(jl,j)/2._jprb
              profiles_ad(j)%q(jl)  =profiles_ad(j)%q(jl)  + ircld_ad%wmixave(jl,j)/2._jprb
              profiles_ad(j)%t(jl-1)=profiles_ad(j)%t(jl-1)+ ircld_ad%tave   (jl,j)/2._jprb
              profiles_ad(j)%t(jl)  =profiles_ad(j)%t(jl)  + ircld_ad%tave   (jl,j)/2._jprb
            endif


          enddo
        enddo
      endif
!-----------------------------------------------------------------------------------------

      opdpcldl   =0._jprb
      opdpaerl   =0._jprb
      opdpcldlsun=0._jprb
      opdpaerlsun=0._jprb

IF (LHOOK) CALL DR_HOOK('RTTOV_OPDPSCATTIR_AD',1_jpim,ZHOOK_HANDLE)
      end subroutine rttov_opdpscattir_ad
