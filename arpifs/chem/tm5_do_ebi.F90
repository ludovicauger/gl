SUBROUTINE TM5_DO_EBI(KIDIA, KFDIA, KLON, KMAXIT, PDT, PRR, PRJ, PY0,PYE, PY, PVD,PRES)


!**   DESCRIPTION 
!     ----------
!
!   Part of TM5 routines for IFS chemistry: 
!--------------------------------------------------------------------------
!   Eulerian backward Iteration
!   Chemistry solver for the CBM4 scheme 
!--------------------------------------------------------------------------
!
!
!
!**   INTERFACE.
!     ----------
!          *TM5_ebi* IS CALLED FROM *CHEM_tm5*.

! INPUTS:
! -------
! KIDIA :  Start of Array  
! KFDIA :  End  of Array 
! KLON  :  Length of Arrays 
! PDT   :  Time step in seconds 
! KMAXIT :  maximum number of iterations, depending on model level 
! PRR  (KLON,NREAC)      : reaction rates
! PRJ  (KLON,NPHOTO)     : photolysis rates
! PY0(KLON,NCHEM)        : initial volume ratios OF TRACERS           (mol/mol)
! PYE(KLON,N_EXTRA)      : some additional (meteo) fields that are required
! PVD  (KLON,NREAC)      : dry deposition velocities (may be equal to zero)
! PRES (KLON)            : FULL-LEVEL PRESSURE           (Pa)
!
!
! OUTPUTS:
! -------
! PY (KLON,NCHEM+3)        : final   volume ratios OF TRACERS           (mol/mol)
!
! LOCAL:
! -------
!
!
!     AUTHOR.
!     -------
!        VINCENT HUIJNEN    *KNMI*
!        TM5-community    
!
!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2009-09-08



USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT, NULERR 
USE YOM_YGFL , ONLY : NCHEM 
USE TM5_CHEM_MODULE, ONLY :  io3 , ih2o2, ich4, ico, &
   &   ihno3,  ich3o2h,  ich2o,  ipar, ieth,  iole,  iald2  , ipan, &
   &   irooh,  iorgntr, iisop,   iso2,   idms,   inh3,   iso4,  inh4, &  
   &   imsa,   imgly, irn222,  ipb210,   ino,   iho2,   ich3o2, &   
   &  ioh,    ino2,   ino3,   in2o5,   ihno4,  ic2o3,   iror,   irxpar, &
   &  ixo2,   ixo2n,   inh2,   ich3oh,   ihcooh,  imcooh,   ic2h6, &
   &   iethoh,   ic3h8,   ic3h6,  iterp,   iispd,  ino3_A, iO3S, iaco2,iacet,  &
!* reaction rates
  & KNOO3,  KHO2NO,  KMO2NO,  KNO2OH, &
  &  KOHHNO3,  KNO2O3,  KNONO3 ,  KNO2NO3 ,  KN2O5,  KHNO4OH ,  KNO2HO2,  KHNO4M  , &
  &  KO3HO2,  KCOOH,  KO3OH,  KHPOH,  KFRMOH,  KCH4OH  ,&
  &  KOHMPER,  KOHROOH,  KMO2HO2 ,  KMO2MO2 ,  KHO2OH  ,  KHO2HO2,  KN2O5AQ ,  KN2O5L  ,&
  &  KH2OH,  KC41,  KC43,  KC44,  KC46,  KC47,  KC48,  KC49,&
  &  KC50,  KC52,  KC53,  KC54,  KC57,  KC58,  KC59,  KC61,& 
  &  KC62,  KC73,  KC76,  KC77,  KC78,  KC79,  KC80,  KC81,&
  &  KC82,  KC83,  KC84,  KC85,  Kdmsoha ,  Kdmsohb,  Kdmsno3 ,  Kso2oh  ,&
  &  Knh3so4 ,  Knh3oh ,  Knh2no  ,  Knh2no2 ,  Knh2ho2 ,  Knh2o2 ,  Knh2o3  ,  kohch3oh,&
  &  kohhcooh,  kno3ho2 ,  kno3mo2 ,  kno3c2o3,  kno3xo2 ,  kohmcooh,  kohc2h6 ,  &
  &  kohethoh,  kohc3h8 ,  kohc3h6 ,  ko3c3h6 ,  kno3c3h6,&
  &  kohterp ,  ko3terp ,  kno3terp,  krn222  , ko3po3 , &
  &  kohacet,kaco2ho2,kaco2mo2,kaco2no,kaco2xo2, &
  &  kxo2xo2n,kxo2n, &
  &  kohispd ,  ko3ispd ,  kno3ispd,  kso2hp,  kso2o3, nreac, n_extra
USE TM5_PHOTOLYSIS_NEW , ONLY : NPHOTO, &
  !* photolysis rates
   & jo3d  ,jno2  ,jh2o2 ,jhno3 ,jhno4 , &
   & jn2o5 ,jach2o,jbch2o,jmepe ,jano3 ,jbno3 ,jpan,  jorgn ,j45   ,j74   , &
   & jrooh ,jo2   ,jispd ,ja_acet,jb_acet  

IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA , KFDIA , KLON , KMAXIT
REAL(KIND=JPRB),INTENT(IN)    :: PDT
REAL(KIND=JPRB),INTENT(IN)    :: PRR(KLON,NREAC)
REAL(KIND=JPRB),INTENT(IN)    :: PRJ(KLON,NPHOTO)   
REAL(KIND=JPRB),INTENT(IN)    :: PY0(KLON,NCHEM)   ! initial concentrations
REAL(KIND=JPRB),INTENT(IN)    :: PVD(KLON,NCHEM)   ! deposition velocities ... in case we apply them here...
REAL(KIND=JPRB),INTENT(IN)    :: PYE(KLON,N_EXTRA)   
REAL(KIND=JPRB),INTENT(INOUT) :: PY(KLON,NCHEM+3)  ! final concentrations
REAL(KIND=JPRB),INTENT(IN)    :: PRES(KLON)        ! full level pressure

! * LOCAL 
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

INTEGER(KIND=JPIM)    :: ITER
REAL (KIND=JPRB)      ::  ZR57, ZR89, ZP1, ZR12, ZR21, ZXL1, ZP2, ZXL2, ZP3, ZP32,&
                      &   ZXL3, ZX1, ZX2, ZX3, ZC1, ZC2, ZC3, ZY2, ZXJT, ZR21T,   &
                      &   ZR12t, ZACUB, ZBCUB, ZCCUB, ZCUBDET, ZDNO2, ZR56,    &
                      &   ZR65, ZR75, ZP5, ZXL5, ZR66, ZX5, ZP6, ZXL6, ZX6, ZC6,  &
                      &   ZXL7, ZY1, ZC7, ZR98, ZP8, ZXL8, ZX4, ZC5, ZXL9,       &
                      &   ZR1920, ZR1919, ZP19, ZXL19, ZR2019, ZXL20, ZXLHNO3, &
                      &   ZPH2O2, ZXLH2O2, ZPCH2O, ZPCO, ZPHNO3, ZXLCH2O,     &
                      &   ZPCH3O2, ZXLCH3O2, ZPCH3O2H, ZXLCH3O2H, ZPALD2,    &
                      &   ZXLALD2, ZPMGLY, ZXLMGLY, ZPOLE, ZXLETH, ZXLOLE,    &
                      &   ZXLISOP, ZPRXPAR, ZXLRXPAR, ZPPAR, ZXLPAR, ZPROR,   &
                      &   ZXLROR, ZPXO2, ZXLXO2, ZPXO2N, ZXLXO2N, ZPROOH, ZXLTERP, &
                      &   ZPHCOOH,ZPMCOOH,ZXLC3H6, &
                      &   ZXLROOH, Zporgntr, ZXLORGNTR, ZXLCO, ZQDMS, ZPSO2, &
                      &   ZQSO2, ZQSO2d, ZQNH3, ZPNH2, ZQNH2, ZQDMS1, ZQDMS2,  &
                      &   ZPMSA, ZPISPD,ZXLISPD,ZXLACET,ZPACO2,ZXLACO2, ZPCH3OH
REAL(KIND=JPRB)       :: ZDT2,ZY0_iacid,ZY_iacid
! * counters
INTEGER(KIND=JPIM) :: JL

!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('TM5_DO_EBI',0,ZHOOK_HANDLE )



ZDT2=PDT*PDT


      DO iter=1        ,KMAXIT


         DO JL=KIDIA,KFDIA
            ! --- Short living compounds & groups
            ! --- First group: NO NO2 O3
            ZP1=PRJ(JL,jbno3)*PY(JL,ino3) ! NOx (NO) emissions are removed here:  ... +emino(JL) ...
            ZR12=0._JPRB
            ZR21=PRR(JL,kho2no)*PY(JL,iho2)+PRR(JL,kmo2no)*PY(JL,ich3o2)&
              &   +PRR(JL,kc79)*PY(JL,ixo2)+PRR(JL,kc46)*PY(JL,ic2o3) &
              &   +PRR(JL,kaco2no)*PY(JL,iaco2)
            ZXL1=PRR(JL,knono3)*PY(JL,ino3)+PRR(JL,kc81)*PY(JL,ixo2n)
            ZXL1 = ZXL1 + PVD(JL,ino)
            ZP2=PRJ(JL,jhno3)*PY(JL,ihno3)+PRJ(JL,jn2o5)*PY(JL,in2o5)&
              &   +PRR(JL,kn2o5)*PY(JL,in2o5)+PRJ(JL,jano3)*PY(JL,ino3)&
              &   +PY(JL,ihno4)*(PRJ(JL,jhno4)+PRR(JL,khno4m)+PRR(JL,khno4oh)&
              &   *PY(JL,ioh))+2.*PRR(JL,knono3)*PY(JL,ino3)*PY(JL,ino)&
              &   +PRR(JL,kc48)*PY(JL,ipan)+PRR(JL,kc59)*PY(JL,iole)*PY(JL,ino3)&
              &   +PRJ(JL,jorgn)*PY(JL,iorgntr) &
              &   +PRJ(JL,jpan)*PY(JL,ipan)&
              &   +0.2*PRR(JL,kc78) *PY(JL,iisop)*PY(JL,ino3)&
              &   +PRR(JL,kno3mo2)*PY(JL,ich3o2)*PY(JL,ino3)&
              &   +PRR(JL,kno3c2o3)*PY(JL,ic2o3)*PY(JL,ino3)&
              &   +PRR(JL,kno3xo2)*PY(JL,ixo2)*PY(JL,ino3)&
              &   +0.47*PRR(JL,kno3terp)*PY(JL,ino3)*PY(JL,iterp)
            ZXL2=PRR(JL,kno2oh)*PY(JL,ioh)+PRR(JL,kno2no3)*PY(JL,ino3)&
              &   +PRR(JL,kno2ho2)*PY(JL,iho2)+PRR(JL,kno2o3)*PY(JL,io3)&
              &   +PRR(JL,kc47)*PY(JL,ic2o3)
            ZXL2 = ZXL2 + PVD(JL,ino2)
            ZP3=PRJ(JL,jano3)*PY(JL,ino3)+PRJ(JL,jo2) ! * O3P + O2 = > O3
            ZXL3=PRR(JL,ko3ho2)*PY(JL,iho2)+PRR(JL,ko3oh)*PY(JL,ioh)&
              &  +PRR(JL,kno2o3)*PY(JL,ino2)+PRJ(JL,jo3d)+PRR(JL,ko3po3)&
              &  +PRR(JL,kc58)*PY(JL,iole)&
              &  +PRR(JL,kc62)*PY(JL,ieth)&
              &  +PRR(JL,kc77)*PY(JL,iisop)&
              &  +PRR(JL,ko3c3h6)*PY(JL,ic3h6)&
              &  +PRR(JL,ko3terp)*PY(JL,iterp)&
              &  +PRR(JL,ko3ispd)*PY(JL,iispd)
            ZXL3 = ZXL3 + PVD(JL,io3)

            ZX1=PY0(JL,ino)+ZP1*PDT
            ZX2=PY0(JL,ino2)+ZP2*PDT
            ZX3=PY0(JL,io3)+ZP3*PDT
            ZC1=1._JPRB+ZXL1*PDT
            ZC2=1._JPRB+ZXL2*PDT
            ZC3=1._JPRB+ZXL3*PDT
            ZY1=PRR(JL,knoo3)*PDT
            ZR21T=ZR21*PDT
            ZR12T=ZR12*PDT
            ZXJT=PRJ(JL,jno2)*PDT
            ZP32=0.4_JPRB*PRR(JL,kc50)*PY(JL,ic2o3)*PY(JL,iho2)
            ! --- Solve unknown x
            ZACUB=-2._JPRB*ZY1*(ZC2+ZR12T+ZC2*ZR21T/ZC1)
            ZBCUB=2._JPRB*ZC1*ZC2*ZC3+2._JPRB*ZC1*ZC3*(ZR12T+ZXJT)+2._JPRB*ZC2*ZC3*ZR21T+&
               &  2._JPRB*ZY1*(ZR12T*(ZX1-ZX2)+2.*ZC2*ZR21T*ZX1/ZC1+ZC2*(ZX1+ZX3))
            ZCCUB=2._JPRB*ZC1*ZC3*ZX2*(ZR12T+ZXJT)-2._JPRB*ZC2*ZC3*ZX1*ZR21T+2._JPRB*ZY1*ZX1*&
               &  (ZX2*ZR12T-ZC2*ZX3-ZC2*ZR21T*ZX1/ZC1)
            ZCUBDET=MAX(0.0_JPRB,ZBCUB*ZBCUB-4.*ZACUB*ZCCUB)
            ZDNO2=(-1._JPRB*ZBCUB+SQRT(ZCUBDET))/(2._JPRB*ZACUB)
            ZDNO2=min(ZX1,ZDNO2)
            PY(JL,ino2)=(ZX2+ZDNO2)/ZC2
            PY(JL,ino)=(ZX1-ZDNO2)/ZC1
            PY(JL,io3)=(ZX3+(ZP32*PDT)+ZXJT*PY(JL,ino2))/(ZC3+ZY1*PY(JL,ino))
            ! --- Second group: PY(JL,iho2) PY(JL,ioh) PY(JL,ihno4)
            ZR57=PRJ(JL,jhno4)+PRR(JL,khno4m)
            ZR56=PRR(JL,kcooh)*PY(JL,ico)+PRR(JL,ko3oh)*PY(JL,io3)+PRR(JL,khpoh)&
               &  *PY(JL,ih2o2)+PRR(JL,kfrmoh)*PY(JL,ich2o)+PRR(JL,kh2oh)



            ZP5=2._JPRB*PRJ(JL,jbch2o)*PY(JL,ich2o)&
              &   +PRR(JL,kmo2no)*PY(JL,ich3o2)*PY(JL,ino)&
              &   +PRJ(JL,jmepe)*PY(JL,ich3o2h)&
              &   +2.0_JPRB*PRJ(JL,j45)*PY(JL,iald2)&
              &   +PRJ(JL,j74)*PY(JL,imgly)+0.11_JPRB*PRR(JL,kc52)*PY(JL,ipar)*PY(JL,ioh)&
              &   +0.94_JPRB*PRR(JL,kc53)*PY(JL,iror)+PRR(JL,kc54)*PY(JL,iror)&
              &   +1.57_JPRB*PRR(JL,kc57)*PY(JL,iole)*PY(JL,ioh)&
              &   +0.76_JPRB*PRR(JL,kc58)*PY(JL,io3)*PY(JL,iole)&
              &   +0.56_JPRB*PRR(JL,kc59)*PY(JL,ino3)*PY(JL,iole)&
              &   +PRR(JL,kc61)*PY(JL,ieth)*PY(JL,ioh)+0.22_JPRB*PRR(JL,kc62)&
              &   *PY(JL,ieth)*PY(JL,io3) &
              &   +0.066_JPRB*PRR(JL,kc77)*PY(JL,iisop)*PY(JL,io3)&
              &   +PRR(JL,kc41)*PY(JL,ich2o)*PY(JL,ino3)&
              &   +0.9_JPRB*PRR(JL,kc84)*PY(JL,ioh)*PY(JL,iorgntr)&
              &   +0.9_JPRB*PRJ(JL,jorgn)*PY(JL,iorgntr)&
              &   +0.8_JPRB*PRR(JL,kc78)*PY(JL,iisop)*PY(JL,ino3)&
              &   +0.32_JPRB*PRR(JL,kmo2mo2)*PY(JL,ich3o2)*PY(JL,ich3o2)&
              &   +0.9_JPRB*PRJ(JL,jrooh)*PY(JL,irooh)&
              &   +PRR(JL,kno3mo2)*PY(JL,ich3o2)*PY(JL,ino3)&
              &   +0.19_JPRB*PRR(JL,ko3c3h6)*PY(JL,io3)*PY(JL,ic3h6)&
              &   +0.28_JPRB*PRR(JL,ko3terp)*PY(JL,io3)*PY(JL,iterp)&
              &   +0.75_JPRB*PRR(JL,kno3terp)*PY(JL,ino3)*PY(JL,iterp)&
              &   +0.154_JPRB*PRR(JL,ko3ispd)*PY(JL,IO3 ) *PY(JL,IISPD)&
              &   +0.925_JPRB*PRR(JL,kno3ispd)*PY(JL,INO3 )*PY(JL,IISPD)&
              &   +1.033_JPRB*PRJ(JL,jispd)*PY(JL,IISPD) &
              &   +PRR(JL,kohch3oh)*PY(JL,ich3oh)&
              &   +PRR(JL,kohhcooh)*PY(JL,ihcooh)&
              &   +PRR(JL,kohethoh)*PY(JL,iethoh)&
              &   +1.22*PRR(JL,kohterp)*PY(JL,iterp)&
              &   +PRR(JL,kohc2h6)*PY(JL,ic2h6)&
              &   +0.5*PRR(JL,kc76)*PY(JL,ioh)*PY(JL,iisop)& ! reduced according to archibald et al, AE, 2011
              &   +0.503*PRR(JL,kohispd)*PY(JL,ioh)*PY(JL,iispd)&
              &   +0.5*PRR(JL,kaco2mo2)*PY(JL,iaco2)*PY(JL,ich3o2)&
              &   +PRR(JL,kaco2no) *PY(JL,iaco2)*PY(JL,ino) 
            ZXL5=PRR(JL,kho2no)   *PY(JL,ino)&
              &  +PRR(JL,kno2ho2)*PY(JL,ino2)&
              &  +PRR(JL,ko3ho2) *PY(JL,io3)&
              &  +PRR(JL,kmo2ho2)*PY(JL,ich3o2)&
              &  +PRR(JL,kc50)   *PY(JL,ic2o3)&
              &  +PRR(JL,kho2oh) *PY(JL,ioh)&
              &  +PRR(JL,kc82)   *PY(JL,ixo2)&
              &  +PRR(JL,kc85)   *PY(JL,ixo2n)&
              &  +PRR(JL,kno3ho2)*PY(JL,ino3)&
              &  +PRR(JL,kaco2ho2)*PY(JL,iaco2)
            ZR66=2._JPRB*PRR(JL,kho2ho2)
            ZX5=PY0(JL,iho2)+ZP5*PDT
            ZR65=PRR(JL,kho2no)*PY(JL,ino)+PRR(JL,ko3ho2)*PY(JL,io3)


            ZP6=PRJ(JL,jhno3)*PY(JL,ihno3)&
             &  +2._JPRB*PRJ(JL,jo3d)*PY(JL,io3)&
             &  +2._JPRB*PRJ(JL,jh2o2)*PY(JL,ih2o2)&
             &  +PRJ(JL,jmepe)*PY(JL,ich3o2h)&
             &  +0.1_JPRB*PRR(JL,kc58)*PY(JL,io3)*PY(JL,iole)&
             &  +0.266_JPRB*PRR(JL,kc77)*PY(JL,iisop)*PY(JL,io3)&
             &  +PRJ(JL,jrooh)*PY(JL,irooh)&
             &  +0.12_JPRB*PRR(JL,kc62)*PY(JL,ieth)*PY(JL,io3)&
             &  +0.33_JPRB*PRR(JL,ko3c3h6)*PY(JL,io3)*PY(JL,ic3h6)&
             &  +0.57_JPRB*PRR(JL,ko3terp)*PY(JL,iterp)*PY(JL,io3)&
             &  +0.268_JPRB*PRR(JL,ko3ispd)*PY(JL,iispd)*PY(JL,io3)
            ZXL6=PRR(JL,khno4oh)*PY(JL,ihno4)&
             &  +PRR(JL,kho2oh)*PY(JL,iho2)&
             &  +PRR(JL,kno2oh)*PY(JL,ino2)&
             &  +PRR(JL,kohhno3)*PY(JL,ihno3)&
             &  +PRR(JL,kcooh)*PY(JL,ico)&
             &  +PRR(JL,ko3oh)*PY(JL,io3)&
             &  +PRR(JL,khpoh)*PY(JL,ih2o2)&
             &  +PRR(JL,kfrmoh)*PY(JL,ich2o)&
             &  +PRR(JL,kch4oh)*PY(JL,ich4)&
             &  +0.7_JPRB*PRR(JL,kohmper)*PY(JL,ich3o2h)&
             &  +PRR(JL,kc43)*PY(JL,iald2)&
             &  +PRR(JL,kc73)*PY(JL,imgly)&
             &  +PRR(JL,kc52)*PY(JL,ipar)&
             &  +PRR(JL,kc57)*PY(JL,iole)&
             &  +PRR(JL,kc61)*PY(JL,ieth)&
             &  +PRR(JL,kc76)*PY(JL,iisop)&
             &  +0.77_JPRB*PRR(JL,kohrooh)*PY(JL,irooh)& ! note: change from '0.7' to '0.77'
             &  +PRR(JL,kc84)*PY(JL,iorgntr)&
             &  +PRR(JL,kh2oh)&
             &  +PRR(JL,kso2oh)*PY(JL,iso2) &  ! bug found by Jason 01/2008
             &  +(PRR(JL,kdmsoha)+PRR(JL,kdmsohb)) *PY(JL,idms) &
             &  +PRR(JL,knh3oh)*PY(JL,inh3)&  !sulfur
             &  +PRR(JL,kohch3oh)*PY(JL,ich3oh)&
             &  +PRR(JL,kohhcooh)*PY(JL,ihcooh)&
             &  +PRR(JL,kohethoh)*PY(JL,iethoh)&
             &  +PRR(JL,kohterp)*PY(JL,iterp)&
             &  +PRR(JL,kohispd)*PY(JL,iispd)&
             &  +PRR(JL,kohmcooh)*PY(JL,imcooh)&
             &  +PRR(JL,kohc2h6)*PY(JL,ic2h6)&
             &  +PRR(JL,kohc3h8)*PY(JL,ic3h8)&
             &  +PRR(JL,kohc3h6)*PY(JL,ic3h6)&
             &  +PRR(JL,kohacet)*PY(JL,iacet)  
            ZX6=PY0(JL,ioh)+ZP6*PDT
            ZC6=1._JPRB+ZXL6*PDT
            ZR75=PRR(JL,kno2ho2)*PY(JL,ino2)
            ZXL7=PRJ(JL,jhno4)+PRR(JL,khno4oh)*PY(JL,ioh)+PRR(JL,khno4m)
            ZXL7 = ZXL7 + PVD(JL,ihno4)
            ZC7=1._JPRB+ZXL7*PDT
            ZY1=ZR57/ZC7
            ZY2=ZR56/ZC6
            ZACUB=ZR66*PDT
            ZBCUB=1._JPRB+ZXL5*PDT-ZDT2*(ZY1*ZR75+ZY2*ZR65)
            ZCCUB=-1._JPRB*ZX5-PDT*(ZY1*PY0(JL,ihno4)+ZY2*ZX6)
            ZCUBDET=ZBCUB*ZBCUB-4._JPRB*ZACUB*ZCCUB
            ZCUBDET=MAX(ZCUBDET,1.E-20_JPRB)
            PY(JL,iho2)=max(0.1_JPRB,(-1._JPRB*ZBCUB+SQRT(ZCUBDET))/(2._JPRB*ZACUB))
            PY(JL,ioh)=(ZX6+ZR65*PY(JL,iho2)*PDT)/ZC6
            PY(JL,ihno4)=(PY0(JL,ihno4)+ZR75*PDT*PY(JL,iho2))/ZC7
            !
            ! --- Third group: NO3 N2O5
            !
            ZR89=PRJ(JL,jn2o5)+PRR(JL,kn2o5)
            ZP8=PRR(JL,kohhno3)*PY(JL,ihno3)*PY(JL,ioh)+PRR(JL,kno2o3)*PY(JL,ino2)*PY(JL,io3)
            ZXL8=PRJ(JL,jbno3)+PRJ(JL,jano3)&
             &    +PRR(JL,knono3)*PY(JL,ino)&
             &    +PRR(JL,kno2no3)*PY(JL,ino2)&
             &    +PRR(JL,kc44)*PY(JL,iald2)&
             &    +PRR(JL,kc59)*PY(JL,iole)&
             &    +PRR(JL,kc78)*PY(JL,iisop)&
             &    +PRR(JL,kc41)*PY(JL,ich2o)&
             &    +PRR(JL,kdmsno3)*PY(JL,idms)&
             &    +PRR(JL,kno3ho2)*PY(JL,iho2)&
             &    +PRR(JL,kno3mo2)*PY(JL,ich3o2)&
             &    +PRR(JL,kno3c2o3)*PY(JL,ic2o3)&
             &    +PRR(JL,kno3xo2)*PY(JL,ixo2)&
             &    +PRR(JL,kno3c3h6)*PY(JL,ic3h6)&
             &    +PRR(JL,kno3terp)*PY(JL,iterp) &
             &    +PRR(JL,kno3ispd)*PY(JL,iispd)
            ZXL8 = ZXL8 + PVD(JL,ino3) 
            ZX4=PY0(JL,ino3)+ZP8*PDT
            ZC5=1._JPRB+ZXL8*PDT
            ZR98=PRR(JL,kno2no3)*PY(JL,ino2)
            ! VH: TM5- precalculate as first order N2O5 loss, this is now done directly in the ebi-solver
            ! PRR(i,j,kn2o5aq) = PRR(i,j,kn2o5aq)*(PY0(JL,iso4) + PY0(JL,imsa)  + PY0(JL,INO3_A) )   
            ZXL9=PRJ(JL,jn2o5)+PRR(JL,kn2o5)+PRR(JL,kn2o5aq)*(PY0(JL,iso4) + PY0(JL,imsa) + PY0(JL,INO3_A)) &
              &   +PRR(JL,kn2o5l)   !cmk rates now idependent from y
            ZXL9 = ZXL9 + PVD(JL,in2o5)
            ZC6=1._JPRB+ZXL9*PDT
            ZC7=(ZC5*ZC6-ZR89*ZR98*ZDT2)
            PY(JL,in2o5)=(ZC5*PY0(JL,in2o5)+ZR98*PDT*ZX4)/ZC7
            PY(JL,ino3)=(ZC6*ZX4+ZR89*PDT*PY0(JL,in2o5))/ZC7
            !
            ! --- Fourth group: C2O3 PAN
            !
            ZR1920=PRR(JL,kc48)+PRJ(JL,jpan)
            ZR1919=PRR(JL,kc49)

            ZP19=PRR(JL,kc43)*PY(JL,iald2)*PY(JL,ioh)&
              &   +PRR(JL,kc44)*PY(JL,iald2)*PY(JL,ino3)&
              &   +PRR(JL,kc73)*PY(JL,imgly)*PY(JL,ioh) &
              &   +PRJ(JL,j74)*PY(JL,imgly)&
              &   +0.2_JPRB*PRR(JL,kc77)*PY(JL,iisop)*PY(JL,io3)&
              &   +0.74_JPRB*PRJ(JL,jrooh)*PY(JL,irooh)&
              &   +0.74_JPRB*PRJ(JL,jorgn)*PY(JL,iorgntr)&
              &   +0.74_JPRB*PRR(JL,kc84)*PY(JL,ioh)*PY(JL,iorgntr)&
              &   +0.39_JPRB*PRR(JL,ko3terp)*PY(JL,io3)*PY(JL,iterp)&
              &   +0.498_JPRB*PRR(JL,kohispd)*PY(JL,ioh)*PY(JL,iispd)&
              &   +0.114_JPRB*PRR(JL,ko3ispd)*PY(JL,io3)*PY(JL,iispd)&
              &   +0.075_JPRB*PRR(JL,kno3ispd)*PY(JL,ino3)*PY(JL,iispd)&
              &   +0.967_JPRB*PRJ(JL,JISPD)*PY(JL,iispd) &
              &   +0.3*PRR(JL,kaco2mo2)*PY(JL,iaco2)*PY(JL,ich3o2)&
              &   +PRR(JL,kaco2no)*PY(JL,iaco2)*PY(JL,ino)&
              &   +PRJ(JL,jb_acet)*PY(JL,iacet)      
            ZXL19=PRR(JL,kc46)*PY(JL,ino)+PRR(JL,kc50)*PY(JL,iho2)&
              &   +PRR(JL,kc47)*PY(JL,ino2)&
              &   +PRR(JL,kno3c2o3)*PY(JL,ino3)
            ZXL19 = ZXL19 + PVD(JL,ic2o3)
            ZR2019=PRR(JL,kc47)*PY(JL,ino2)
            ZXL20=PRR(JL,kc48)+PRJ(JL,jpan)
            ZXL20 = ZXL20 + PVD(JL,ipan)
            ZACUB=2._JPRB*ZR1919*PDT*(1._JPRB+ZXL20*PDT)
            ZBCUB=(1._JPRB+ZXL20*PDT)*(1+ZXL19*PDT)-ZR1920*PDT*ZR2019*PDT
            ZCCUB=(1._JPRB+ZXL20*PDT)*(PY0(JL,ic2o3)+ZP19*PDT)+ZR1920*PDT*PY0(JL,ipan)
            ZCUBDET=ZBCUB*ZBCUB+4._JPRB*ZACUB*ZCCUB
            PY(JL,ic2o3)=max(1e-8_JPRB,(-1._JPRB*ZBCUB+SQRT(MAX(0.0_JPRB,ZCUBDET)))/(2._JPRB*ZACUB))    !cmk  put max here....
            PY(JL,ipan)=(PY0(JL,ipan)+ZR2019*PY(JL,ic2o3)*PDT)/(1._JPRB+ZXL20*PDT)
            !
            ! --- CH4 chemistry (short living radicals)
            !
            ZPCH3O2=PRR(JL,kch4oh)*PY(JL,ich4)*PY(JL,ioh) &
             &   +0.7_JPRB*PRR(JL,kohmper)*PY(JL,ioh)*PY(JL,ich3o2h)&
             &   +PRR(JL,kno3c2o3)*PY(JL,ino3)*PY(JL,ic2o3)&
             &   +PRR(JL,kc46)*PY(JL,ino)*PY(JL,ic2o3)&
             &   +2.0_JPRB*PRR(JL,kc49)*PY(JL,ic2o3)*PY(JL,ic2o3)&
             &   +PRJ(JL,j45)*PY(JL,iald2)&
             &   +0.74_JPRB*PRJ(JL,jrooh)*PY(JL,irooh)&
             &   +0.74_JPRB*PRR(JL,kc84)*PY(JL,iorgntr)&
             &   +0.74_JPRB*PRJ(JL,jorgn)*PY(JL,iorgntr)&
             &   +PRR(JL,kohmcooh)*PY(JL,ioh)*PY(JL,imcooh)&
             &   +0.31_JPRB*PRR(JL,ko3c3h6)*PY(JL,io3)*PY(JL,ic3h6)&
             &   +0.39_JPRB*PRR(JL,ko3terp)*PY(JL,iterp)*PY(JL,io3) &
             &   +2.0*PRJ(JL,ja_acet)*PY(JL,iacet)+PRJ(JL,jb_acet)*PY(JL,iacet)
            ZXLCH3O2=PRR(JL,kmo2no)*PY(JL,ino)+PRR(JL,kmo2ho2)*PY(JL,iho2)&
             &    +2.0_JPRB*PRR(JL,kmo2mo2)*PY(JL,ich3o2)+PRR(JL,kno3mo2)*PY(JL,ino3) &
             &    +PRR(JL,kaco2mo2)*PY(JL,iaco2)
            PY(JL,ich3o2)=(PY0(JL,ich3o2)+ZPCH3O2*PDT)/(1._JPRB+ZXLCH3O2*PDT)
            !
            ! -------- ISPD chemistry 
            !
            ZPISPD=0.912*PRR(JL,kc76)*PY(JL,IOH)*PY(JL,IISOP)&
              &  +0.65*PRR(JL,kc77)*PY(JL,IO3)*PY(JL,IISOP)&
              &  +0.2*PRR(JL,kc78)*PY(JL,INO3)*PY(JL,IISOP)
            ZXLISPD=PRR(JL,kohispd)*PY(JL,ioh)&
             &  +PRR(JL,ko3ispd)*PY(JL,io3)&
             &  +PRR(JL,kno3ispd)*PY(JL,ino3)&
             &  +PRJ(JL,jispd)
            PY(JL,iispd)=(PY0(JL,iispd)+ZPISPD*PDT)/(1._JPRB+ZXLISPD*PDT)
            !
            ! -------- ACO2 chemistry 
            !
            Zpaco2=PRR(JL,kohacet)*PY(JL,iacet)*PY(JL,ioh)
          
            Zxlaco2=PRR(JL,kaco2ho2)*PY(JL,iho2)+PRR(JL,kaco2mo2)*PY(JL,ich3o2)&
              &   +PRR(JL,kaco2no)*PY(JL,ino)+PRR(JL,kaco2xo2)*PY(JL,ixo2)
          
            PY(JL,iaco2)=(PY0(JL,iaco2)+Zpaco2*PDT)/(1._JPRB+Zxlaco2*PDT)
            !
            ! --- CBM4 chem.(short living compounds & operators)
            !
            ZPRXPAR=0.11_JPRB*PRR(JL,kc52)*PY(JL,ioh)*PY(JL,ipar)&
             &  +2.1_JPRB*PRR(JL,kc53)*PY(JL,iror)&
             &  +0.7_JPRB*PRR(JL,kc57)*PY(JL,iole)*PY(JL,ioh)&
             &  +PRR(JL,kc58)*PY(JL,io3)*PY(JL,iole)&
             &  +PRR(JL,kc59)*PY(JL,iole)*PY(JL,ino3)&
             &  +PRR(JL,kohrooh)*PY(JL,ioh)*PY(JL,irooh)&
             &  +1.98_JPRB*PRJ(JL,jrooh)*PY(JL,irooh)&
             &  +1.98_JPRB*PRR(JL,kc84)*PY(JL,ioh)*PY(JL,iorgntr)&
             &  +1.98_JPRB*PRJ(JL,jorgn)*PY(JL,iorgntr)

            ZXLRXPAR=PRR(JL,kc83)*PY(JL,ipar)
            PY(JL,irxpar)=(PY0(JL,irxpar)+ZPRXPAR*PDT)/(1._JPRB+ZXLRXPAR*PDT)
            ZXLISOP=PRR(JL,kc76)*PY(JL,ioh)+PRR(JL,kc77)*PY(JL,io3)+PRR(JL,kc78)*PY(JL,ino3)
            PY(JL,iisop)=PY0(JL,iisop)/(1._JPRB+ZXLISOP*PDT)
            ZPROR=0.76_JPRB*PRR(JL,kc52)*PY(JL,ipar)*PY(JL,ioh)+0.02_JPRB*PRR(JL,kc53)*PY(JL,iror)
            ZXLROR=PRR(JL,kc53)+PRR(JL,kc54)
            PY(JL,iror)=(PY0(JL,iror)+ZPROR*PDT)/(1._JPRB+ZXLROR*PDT)

            ZXLTERP=PRR(JL,kohterp)*PY(JL,ioh)+PRR(JL,ko3terp)*PY(JL,io3)&
             & +PRR(JL,kno3terp)*PY(JL,ino3)     
            PY(JL,iterp)=PY0(JL,iterp)/(1.+ZXLTERP*PDT)

            ZPXO2=PRR(JL,kc73)*PY(JL,imgly)*PY(JL,ioh)+0.87_JPRB*PRR(JL,kc52)*PY(JL,ipar)*PY(JL,ioh)&
             &    +0.96_JPRB*PRR(JL,kc53)*PY(JL,iror)+0.8_JPRB*PRR(JL,kc57)*PY(JL,iole)*PY(JL,ioh)&
             &    +0.22_JPRB*PRR(JL,kc58)*PY(JL,io3)*PY(JL,iole)+0.91*PRR(JL,kc59)&
             &    *PY(JL,iole)*PY(JL,ino3)+PRR(JL,kc61)*PY(JL,ieth)*PY(JL,ioh)&
             &    +0.991_JPRB*PRR(JL,kc76)*PY(JL,iisop)*PY(JL,ioh)&
             &    +PRR(JL,KC78)*PY(JL,IISOP)*PY(JL,INO3) &
             &    +0.77_JPRB*PRR(JL,kohrooh)*PY(JL,irooh)*PY(JL,ioh)&
             &    +0.5_JPRB*PRJ(JL,jrooh)*PY(JL,irooh)&         
             &    +0.51_JPRB*PRR(JL,kc84)*PY(JL,ioh)*PY(JL,iorgntr)&
             &    +0.51_JPRB*PRJ(JL,jorgn)*PY(JL,iorgntr)&
             &    +0.2_JPRB*PRR(JL,kc77)*PY(JL,iisop)*PY(JL,io3)&
             &    +0.1_JPRB*PRR(JL,kohethoh)*PY(JL,ioh)*PY(JL,iethoh)&
             &    +0.991_JPRB*PRR(JL,kohc2h6)*PY(JL,ioh)*PY(JL,ic2h6)&
             &    +PRR(JL,kohc3h8)*PY(JL,ic3h8)*PY(JL,ioh)&
             &    +PRR(JL,kohc3h6)*PY(JL,ic3h6)*PY(JL,ioh)&
             &    +1.25_JPRB*PRR(JL,kohterp)*PY(JL,ioh)*PY(JL,iterp)&
             &    +0.76_JPRB*PRR(JL,ko3terp)*PY(JL,io3)*PY(JL,iterp)&
             &    +1.03_JPRB*PRR(JL,kno3terp)*PY(JL,ino3)*PY(JL,iterp)&
             &    +0.713_JPRB*PRR(JL,kohispd)*PY(JL,ioh)*PY(JL,iispd)&
             &    +0.064_JPRB*PRR(JL,ko3ispd)*PY(JL,io3)*PY(JL,iispd)&
             &    +0.075_JPRB*PRR(JL,kno3ispd)*PY(JL,ino3)*PY(JL,iispd)&
             &    +0.7_JPRB*PRJ(JL,jispd)           
            ZXLXO2=PRR(JL,kc79)*PY(JL,ino)+2.*PRR(JL,kc80)*PY(JL,ixo2)&
             &    +PRR(JL,kc82)*PY(JL,iho2)+PRR(JL,kno3xo2)*PY(JL,ino3)&
             &    +PRR(JL,kaco2xo2)*PY(JL,iaco2)+PRR(JL,kxo2xo2n)*PY(JL,ixo2n)

            PY(JL,ixo2)=(PY0(JL,ixo2)+ZPXO2*PDT)/(1.+ZXLXO2*PDT)

            ZPXO2N=0.13_JPRB*PRR(JL,kc52)*PY(JL,ipar)*PY(JL,ioh) &
             &    +0.04*PRR(JL,kc53)*PY(JL,iror)&
             &    +0.09_JPRB*PRR(JL,kc59)*PY(JL,iole)*PY(JL,ino3)&
             &    +0.009_JPRB*PRR(JL,kohc2h6)*PY(JL,ioh)*PY(JL,ic2h6)&
             &    +0.088_JPRB*PRR(JL,kc76)*PY(JL,iisop)*PY(JL,ioh)&
             &    +0.25_JPRB*PRR(JL,kohterp)*PY(JL,ioh)*PY(JL,iterp)&
             &    +0.18_JPRB*PRR(JL,ko3terp)*PY(JL,io3)*PY(JL,iterp)&
             &    +0.25_JPRB*PRR(JL,kno3terp)*PY(JL,ino3)*PY(JL,iterp)
            ZXLXO2N=PRR(JL,kc81)*PY(JL,ino)+PRR(JL,kc85)*PY(JL,iho2) &
             &    +PRR(JL,kxo2xo2n)*PY(JL,ixo2n)+PRR(JL,kxo2n)*PY(JL,ixo2n)

            PY(JL,ixo2n)=(PY0(JL,ixo2n)+ZPXO2N*PDT)/(1._JPRB+ZXLXO2N*PDT)
        
         ENDDO !JL

         IF ( mod(iter,2) == 0 ) THEN

            DO JL=KIDIA,KFDIA
               ! --- Species with intermediate lifetimes
               ! --- Inorganic compounds (HNO3 H2O2)
               ! 
               ! VH: TM5-precalculate as first order N2O5 loss, this is now done directly in the ebi-solver
               ! PRR(i,j,kn2o5aq) = PRR(i,j,kn2o5aq)*(PY0(JL,iso4) + PY0(JL,imsa)  )   
               ZPHNO3=PRR(JL,kno2oh)*PY(JL,ino2)*PY(JL,ioh)&
                &    +2._JPRB*(PRR(JL,kn2o5aq)*(PY0(JL,iso4) + PY0(JL,imsa) + PY0(JL,ino3_a))+PRR(JL,kn2o5l))*PY(JL,in2o5)&
                &    +PRR(JL,kc44)*PY(JL,iald2)*PY(JL,ino3)&
                &    +PRR(JL,kc41)*PY(JL,ich2o)*PY(JL,ino3)&
                &    +PRR(JL,kc84)*PY(JL,ioh)*PY(JL,iorgntr)&
                &    +PRR(JL,kno3ho2)*PY(JL,ino3)*PY(JL,iho2)&
                &    +0.15_JPRB*PRR(JL,kno3ispd)*PY(JL,INO3)*PY(JL,IISPD)
               ZXLHNO3=PRJ(JL,jhno3)+PRR(JL,kohhno3)*PY(JL,ioh)
               ZXLHNO3=ZXLHNO3 + PVD(JL,ihno3)
               PY(JL,ihno3)=(PY0(JL,ihno3)+ZPHNO3*PDT)/(1._JPRB+ZXLHNO3*PDT)
               ZPH2O2=PRR(JL,kho2ho2)*PY(JL,iho2)*PY(JL,iho2)
               ZXLH2O2=PRJ(JL,jh2o2)+PRR(JL,khpoh)*PY(JL,ioh)
               ZXLH2O2=ZXLH2O2 + PVD(JL,ih2o2)
               PY(JL,ih2o2)=(PY0(JL,ih2o2)+ZPH2O2*PDT)/(1._JPRB+ZXLH2O2*PDT)
               ! --- CH4-chemistry (methyl peroxide formaldehyde)
               ZPCH3O2H=PRR(JL,kmo2ho2)*PY(JL,ich3o2)*PY(JL,iho2)
               ZXLCH3O2H=PRR(JL,kohmper)*PY(JL,ioh)+PRJ(JL,jmepe)
               ZXLCH3O2H=ZXLCH3O2H + PVD(JL,ich3o2h)
               PY(JL,ich3o2h)=(PY0(JL,ich3o2h)+ZPCH3O2H*PDT)/(1._JPRB+ZXLCH3O2H*PDT)

               ZPCH2O=0.3*PRR(JL,kohmper)*PY(JL,ich3o2h)*PY(JL,ioh)&
                &  +PRR(JL,kmo2no)*PY(JL,ich3o2)*PY(JL,ino)&
                &  +0.66_JPRB*PRR(JL,kmo2mo2)*PY(JL,ich3o2)*PY(JL,ich3o2)&
                &  +PRJ(JL,jmepe)*PY(JL,ich3o2h)&
                &  +0.8_JPRB*PRR(JL,kc57)*PY(JL,iole)*PY(JL,ioh)&
                &  +0.74_JPRB*PRR(JL,kc58)*PY(JL,iole)*PY(JL,io3)&
                &  +PRR(JL,kc59)*PY(JL,iole)*PY(JL,ino3)&
                &  +1.56_JPRB*PRR(JL,kc61)*PY(JL,ieth)*PY(JL,ioh)&
                &  +PRR(JL,kc62)*PY(JL,ieth)*PY(JL,io3)&
                &  +0.629_JPRB*PRR(JL,kc76)*PY(JL,iisop)*PY(JL,ioh)&
                &  +0.6_JPRB*PRR(JL,kc77)*PY(JL,iisop)*PY(JL,io3)&
                &  +0.03_JPRB*PRR(JL,kc78)*PY(JL,iisop)*PY(JL,ino3)&
                &  +PRR(JL,kohch3oh)*PY(JL,ioh)*PY(JL,ich3oh)&
                &  +PRR(JL,kno3mo2)*PY(JL,ino3)*PY(JL,ich3o2)&
                &  +0.1_JPRB*PRR(JL,kohethoh)*PY(JL,ioh)*PY(JL,iethoh)&
                &  +0.54_JPRB*PRR(JL,ko3c3h6)*PY(JL,io3)*PY(JL,ic3h6)&
                &  +1.22_JPRB*PRR(JL,kohterp)*PY(JL,ioh)*PY(JL,iterp)&
                &  +1.8_JPRB*PRR(JL,ko3terp)*PY(JL,io3)*PY(JL,iterp)&
                &  +0.167_JPRB*PRR(JL,kohispd)*PY(JL,ioh)*PY(JL,iispd)&
                &  +0.15_JPRB*PRR(JL,ko3ispd)*PY(JL,io3)*PY(JL,iispd)&
                &  +0.282_JPRB*PRR(JL,kno3ispd)*PY(JL,ino3)*PY(JL,iispd)&
                &  +0.9_JPRB*PRJ(JL,jispd)*PY(JL,iispd) &
                &  +PRR(JL,kaco2no)*PY(JL,iaco2)*PY(JL,ino)


               ZXLCH2O=PRJ(JL,jach2o)+PRJ(JL,jbch2o)+PY(JL,ioh)*PRR(JL,kfrmoh) &
                &  +PRR(JL,kc41)*PY(JL,ino3)
               ZXLCH2O=ZXLCH2O + PVD(JL,ich2o)
               PY(JL,ich2o)=(PY0(JL,ich2o)+ZPCH2O*PDT)/(1._JPRB+ZXLCH2O*PDT)
               !
               ! --- CBIV-elements for higher HC-chemistry: ALD2 MGLY
               ! --- ETH OLE ISOP ROOH ORGNTR
               !
               ZPALD2=0.11*PRR(JL,kc52)*PY(JL,ipar)*PY(JL,ioh)&
                & +1.1_JPRB*PRR(JL,kc53)*PY(JL,iror)&
                & +0.95_JPRB*PRR(JL,kc57)*PY(JL,iole)*PY(JL,ioh)&
                & +0.5_JPRB*PRR(JL,kc58)*PY(JL,iole)*PY(JL,io3)&
                & +0.91_JPRB*PRR(JL,kc59)*PY(JL,iole)*PY(JL,ino3)&
                & +0.22_JPRB*PRR(JL,kc61)*PY(JL,ieth)*PY(JL,ioh)&
                & +0.8_JPRB*PRR(JL,kc78)*PY(JL,iisop)*PY(JL,ino3)&
                & +0.04_JPRB*PRR(JL,kohrooh)*PY(JL,ioh)*PY(JL,irooh)&
                & +0.991*PRR(JL,kohc2h6)*PY(JL,ioh)*PY(JL,ic2h6)&
                & +0.3_JPRB*PRJ(JL,jrooh)*PY(JL,irooh)&
                & +0.3*PRR(JL,kc84)*PY(JL,ioh)*PY(JL,iorgntr)&
                & +0.3_JPRB*PRJ(JL,jorgn)*PY(JL,iorgntr)&
                & +PRR(JL,kohethoh)*PY(JL,ioh)*PY(JL,iethoh)&
                & +0.5_JPRB*PRR(JL,ko3c3h6)*PY(JL,io3)*PY(JL,ic3h6)&
                & +0.47_JPRB*PRR(JL,kohterp)*PY(JL,ioh)*PY(JL,iterp)&
                & +0.21_JPRB*PRR(JL,ko3terp)*PY(JL,io3)*PY(JL,iterp)&
                & +0.47_JPRB*PRR(JL,kno3terp)*PY(JL,ino3)*PY(JL,iterp)&
                & +0.273_JPRB*PRR(JL,kohispd)*PY(JL,ioh)*PY(JL,iispd)&
                & +0.02_JPRB*PRR(JL,ko3ispd)*PY(JL,io3)*PY(JL,iispd)&
                & +0.357_JPRB*PRR(JL,kno3ispd)*PY(JL,ino3)*PY(JL,iispd)&
                & +0.067_JPRB*PRJ(JL,jispd)*PY(JL,iispd) &
                & +0.7*PRR(JL,kaco2mo2)*PY(JL,iaco2)*PY(JL,ich3o2)

               ZXLALD2=PRR(JL,kc43)*PY(JL,ioh)+PRR(JL,kc44)*PY(JL,ino3)+PRJ(JL,j45)
               ZXLALD2=ZXLALD2 + PVD(JL,iald2)
               PY(JL,iald2)=(PY0(JL,iald2)+ZPALD2*PDT)/(1._JPRB+ZXLALD2*PDT)
               ZPMGLY=0.19_JPRB*PRR(JL,kohrooh)*PY(JL,ioh)*PY(JL,irooh)&
                & +0.168_JPRB*PRR(JL,kohispd)*PY(JL,iispd)*PY(JL,ioh)&
                & +0.85_JPRB*PRR(JL,ko3ispd)*PY(JL,iispd)*PY(JL,io3) &
                & +0.5*PRR(JL,kaco2mo2)*PY(JL,iaco2)*PY(JL,ich3o2)
               ZXLMGLY=PRR(JL,kc73)*PY(JL,ioh)+PRJ(JL,j74)
               PY(JL,imgly)=(PY0(JL,imgly)+ZPMGLY*PDT)/(1._JPRB+ZXLMGLY*PDT)
               ZXLETH=PRR(JL,kc61)*PY(JL,ioh)+PRR(JL,kc62)*PY(JL,io3)
               PY(JL,ieth)=PY0(JL,ieth)/(1._JPRB+ZXLETH*PDT)
               ZPOLE=0._JPRB
               ZXLOLE=PRR(JL,kc57)*PY(JL,ioh)+PRR(JL,kc58)*PY(JL,io3)+PRR(JL,kc59)*PY(JL,ino3)
               PY(JL,iole)=(PY0(JL,iole)+ZPOLE*PDT)/(1._JPRB+ZXLOLE*PDT)
               ZPROOH=PRR(JL,kc82)*PY(JL,ixo2)*PY(JL,iho2)&
                 &   +PRR(JL,kc85)*PY(JL,iho2)*PY(JL,ixo2n) &
                 &   +PRR(JL,kaco2ho2)*PY(JL,iaco2)*PY(JL,iho2)
               ZXLROOH=PRJ(JL,jrooh)+PRR(JL,kohrooh)*PY(JL,ioh)
               ZXLROOH = ZXLROOH + PVD(JL,irooh)
               PY(JL,irooh)=(PY0(JL,irooh)+ZPROOH*PDT)/(1._JPRB+ZXLROOH*PDT)

               ZPORGNTR=PRR(JL,kc81)*PY(JL,ino)*PY(JL,ixo2n)&
                & +0.8_JPRB*PRR(JL,kc78)*PY(JL,iisop)*PY(JL,ino3)&
                & +PRR(JL,kno3c3h6)*PY(JL,ic3h6)*PY(JL,ino3)&
                & +0.53_JPRB*PRR(JL,kno3terp)*PY(JL,ino3)*PY(JL,iterp)&
                & +0.85_JPRB*PRR(JL,KNO3ISPD)*PY(JL,INO3)*PY(JL,IISPD)

               ZXLORGNTR=PRR(JL,kc84)*PY(JL,ioh)+PRJ(JL,jorgn)
               ZXLORGNTR=ZXLORGNTR+PVD(JL,iorgntr)

               PY(JL,iorgntr)=(PY0(JL,iorgntr)+ZPORGNTR*PDT)/(1._JPRB+ZXLORGNTR*PDT)

               ZXLACET=PRJ(JL,ja_acet)+PRJ(JL,jb_acet)+PRR(JL,kohacet)*PY(JL,ioh)
               
               PY(JL,iacet)=PY0(JL,iacet)/(1.+ZXLACET*PDT)       


               ! gas phase sulfur   & ammonia

               ZQDMS1=PRR(JL,kdmsoha)*PY(JL,ioh)+PRR(JL,kdmsno3)*PY(JL,ino3)
               ZQDMS2=PRR(JL,kdmsohb)*PY(JL,ioh)
               ZQDMS=ZQDMS1+ZQDMS2
               PY(JL,idms)=PY0(JL,idms)/(1._JPRB+ZQDMS*PDT)
               ZPSO2=PY(JL,idms)*(ZQDMS1+0.75_JPRB*ZQDMS2)
               ZPMSA=PY(JL,idms)*0.25_JPRB*ZQDMS2
               ZQSO2=PRR(JL,kso2oh)*PY(JL,ioh)
               ZQSO2d=ZQSO2 + PVD(JL,iso2)
               PY(JL,iso2)=(PY0(JL,iso2)+ZPSO2*PDT) /(1._JPRB+ZQSO2d*PDT)  !ZQSO2d includes deposition
               PY(JL,imsa)=(PY0(JL,imsa)+ZPMSA*PDT) /(1._JPRB+PVD(JL,imsa)*PDT)  
               PY(JL,iso4)=(PY0(JL,iso4)+ZQSO2*PY(JL,iso2)*PDT) /(1._JPRB + PVD(JL,iso4)*PDT)   

               ! VH/FD include dry dep for no3_a? (should be copy of so4)
               PY(JL,ino3_a)=PY0(JL,ino3_a) /(1._JPRB+PVD(JL,ino3_a)*PDT) 
               ZY0_iacid=max(2._JPRB*PY0(JL,iso4)+PY0(JL,imsa)-PY0(JL,inh4),0._JPRB)
               ZY_iacid =(ZY0_iacid+(ZPMSA+2.*ZQSO2*PY(JL,iso2))*PDT)/&
                  &  (1._JPRB+PRR(JL,knh3SO4)*PY(JL,inh3)*PDT)
               PY(JL,inh4)=(PY0(JL,inh4))/(1._JPRB+PVD(JL,inh4)*PDT)
               ZPNH2=PY(JL,ioh)*PRR(JL,knh3oh)
               ZQNH3 = ZPNH2+ PVD(JL,inh3)
               PY(JL,inh3)=PY0(JL,inh3)/(1._JPRB+ZQNH3*PDT)
               ZQNH2= PRR(JL,knh2no)*PY(JL,ino)+PRR(JL,knh2no2)*PY(JL,ino2)&
                  &  +PRR(JL,knh2ho2)*PY(JL,iho2) +PRR(JL,knh2o2)+PRR(JL,knh2o3)*PY(JL,io3)
               PY(JL,inh2)=(PY0(JL,inh2)+PY(JL,inh3)*ZPNH2*PDT)/(1._JPRB+ZQNH2*PDT)
            ENDDO  !JL

         ENDIF

         IF ( mod(iter,KMAXIT) == 0 ) THEN

            ! --- Long living compounds
            DO JL=KIDIA,KFDIA
               PY(JL,ich4)=PY0(JL,ich4)/(1._JPRB+PRR(JL,kch4oh)*PY(JL,ioh)*PDT)

               ZPCO=PY(JL,ich2o)*(PRJ(JL,jach2o)+PRJ(JL,jbch2o)&
               & +PY(JL,ioh)*PRR(JL,kfrmoh))&
               & +PRJ(JL,j45)*PY(JL,iald2)&
               & +PRJ(JL,j74)*PY(JL,imgly)&
               & +0.62_JPRB*PRR(JL,kc57)*PY(JL,iole)*PY(JL,ioh)&
               & +0.65_JPRB*PRR(JL,kc58)*PY(JL,iole)*PY(JL,io3)&
               & +0.56_JPRB*PRR(JL,kc59)*PY(JL,iole)*PY(JL,ino3)&
               & +0.24_JPRB*PRR(JL,kc62)*PY(JL,ieth)*PY(JL,io3)&
               & +0.066_JPRB*PRR(JL,kc77)*PY(JL,iisop)*PY(JL,io3)&
               & +PRR(JL,kc41)*PY(JL,ich2o)*PY(JL,ino3)&
               & +0.56_JPRB*PRR(JL,ko3c3h6)*PY(JL,io3)*PY(JL,ic3h6)&
               & +0.47_JPRB*PRR(JL,kohterp)*PY(JL,ioh)*PY(JL,iterp)&
               & +0.211_JPRB*PRR(JL,ko3terp)*PY(JL,io3)*PY(JL,iterp)&
               & +0.47_JPRB*PRR(JL,kno3terp)*PY(JL,ino3)*PY(JL,iterp)&
               & +0.334_JPRB*PRR(JL,kohispd)*PY(JL,ioh)*PY(JL,iispd)&
               & +0.225_JPRB*PRR(JL,ko3ispd)*PY(JL,io3)*PY(JL,iispd)&
               & +0.643*PRR(JL,kno3ispd)*PY(JL,ino3)*PY(JL,iispd)&
               & +0.333*PRJ(JL,jispd)*PY(JL,iispd)&
               & +PRJ(JL,ja_acet)*PY(JL,iacet) 
               ZXLCO = PRR(JL,kcooh)*PY(JL,ioh)
               ZXLCO = ZXLCO + PVD(JL,ico)
               PY(JL,ico)=(PY0(JL,ico)+ZPCO*PDT)/(1._JPRB+ZXLCO*PDT)

               ZPCH3OH = 0.34_JPRB*PRR(JL,kmo2mo2)*PY(JL,ich3o2)*PY(JL,ich3o2) &
               & + 0.5*PRR(JL,kaco2mo2)*PY(JL,ich3o2)*PY(JL,iaco2)
               PY(JL,ich3oh)=(PY0(JL,ich3oh)+(ZPCH3OH*PDT))/&
                &     (1._JPRB+(PVD(JL,ich3oh)+PRR(JL,kohch3oh)*PY(JL,ioh))*PDT)
               ZPHCOOH=0.52_JPRB*PRR(JL,kc62)*PY(JL,io3)*PY(JL,ieth) &
               & + 0.25*PRR(JL,ko3c3h6)*PY(JL,io3)*PY(JL,ic3h6)      
               PY(JL,ihcooh)=(PY0(JL,ihcooh)+(ZPHCOOH*PDT))/&
                &     (1._JPRB+PRR(JL,kohhcooh)*PY(JL,ioh)*PDT)
                     
               ZPMCOOH=0.4_JPRB*PRR(JL,kc50)*PY(JL,ic2o3)*PY(JL,iho2)
                             
               PY(JL,imcooh)=(PY0(JL,imcooh)+(ZPMCOOH*PDT))/&
                &     (1._JPRB+(PVD(JL,imcooh)+PRR(JL,kohmcooh)*PY(JL,ioh))*PDT)
                     
                     
               PY(JL,ic2h6)=(PY0(JL,ic2h6))/&
                &    (1._JPRB+PRR(JL,kohc2h6)*PY(JL,ioh)*PDT)
           
               PY(JL,iethoh)=(PY0(JL,iethoh)/(1._JPRB+(PVD(JL,iethoh)+PRR(JL,kohethoh)*PY(JL,ioh))*PDT))
           
               PY(JL,ic3h8)=(PY0(JL,ic3h8)/(1._JPRB+PRR(JL,kohc3h8)*PY(JL,ioh)*PDT))
          
               ZXLC3H6=PRR(JL,kohc3h6)*PY(JL,ioh)&
                &  +PRR(JL,ko3c3h6)*PY(JL,io3)&
                &  +PRR(JL,kno3c3h6)*PY(JL,ino3)
               PY(JL,ic3h6)=(PY0(JL,ic3h6)/(1._JPRB+ZXLC3H6*PDT))
                             
               ZPPAR=0.35_JPRB*PRR(JL,kc77)*PY(JL,iisop)*PY(JL,io3)&
                & +2.4_JPRB*PRR(JL,kc78)*PY(JL,iisop)*PY(JL,ino3)&
                & +5.0_JPRB*PRR(JL,kohterp)*PY(JL,ioh)*PY(JL,iterp)&
                & +6.0_JPRB*PRR(JL,ko3terp)*PY(JL,io3)*PY(JL,iterp)&
                & +1.565_JPRB*PRR(JL,kohispd)*PY(JL,ioh)*PY(JL,iispd)&
                & +0.36_JPRB*PRR(JL,ko3ispd)*PY(JL,io3)*PY(JL,iispd)&
                & +1.282_JPRB*PRR(JL,kno3ispd)*PY(JL,ino3)*PY(JL,iispd)&
                & +0.832_JPRB*PRJ(JL,jispd)*PY(JL,iispd) &
                & +0.6*PRR(JL,kaco2mo2)*PY(JL,ich3o2)*PY(JL,iaco2)  
                
               ZXLPAR=PRR(JL,kc52)*PY(JL,ioh)+PRR(JL,kc83)*PY(JL,irxpar)
               PY(JL,ipar)=(PY0(JL,ipar)+ZPPAR*PDT)/(1._JPRB+ZXLPAR*PDT)

               !
               !cmk ____added rn222 chemistry in EBI language
               !
               PY(JL,irn222) = PY0(JL,irn222)/(1._JPRB+PRR(JL,krn222)*PDT)
               PY(JL,ipb210) = PY0(JL,ipb210)+PY0(JL,irn222)-PY(JL,irn222)
               !IF(y(JL,ipb210) < 0.0 .or. PY(JL,irn222) < 0.0) THEN
               !   print *, 'Negatives .....rn222, pb210', PY0(JL,irn222), PY(JL,irn222) , PY0(JL,ipb210),  PY(JL,ipb210)
               !ENDIF
            ENDDO   !JL

         ENDIF

      ENDDO !ITER


      ! Special treatment for O3S: Only loss in troposphere, here defined
      ! Pressure larger than 140 hPa everywhere
      DO JL=KIDIA,KFDIA
        IF (PRES(JL) < 14000) THEN ! 
           ZP3 = PRJ(JL,jano3)*PY(JL,ino3) &
             & + PRJ(JL,jno2)*PY(JL,ino2) &
             & + PRJ(JL,jo2)
           ZXL3= PRR(JL,ko3ho2)*PY(JL,iho2) &
             & + PRR(JL,ko3oh)*PY(JL,ioh) &
             & + PRR(JL,kno2o3)*PY(JL,ino2) &
             & + PRR(JL,ko3po3)&
             & + PRJ(JL,jo3d) &
             & + PRR(JL,knoo3)*PY(JL,ino) &
             & + PRR(JL,kc62)*PY(JL,ieth) &
             & + PRR(JL,kc58)*PY(JL,iole) &
             & + PRR(JL,kc77)*PY(JL,iisop) &
             & + PRR(JL,ko3c3h6)*PY(JL,ic3h6) &
             & + PRR(JL,ko3terp)*PY(JL,iterp) &
             & + PRR(JL,ko3ispd)*PY(JL,iispd)
           PY(JL,io3s)=(PY(JL,io3s)+ZP3*PDT)/(1.+ZXL3*PDT)
        ELSE  
           ZP3 = 0.
           ZXL3= PRR(JL,ko3ho2)*PY(JL,iho2)&
              & + PRR(JL,ko3oh)*PY(JL,ioh)&
              & + PRR(JL,ko3po3)&
              & + PRJ(JL,jo3d)&
              & + PRR(JL,kc62)*PY(JL,ieth)&
              & + PRR(JL,kc58)*PY(JL,iole)&
              & + PRR(JL,kc77)*PY(JL,iisop)&
              & + PRR(JL,ko3c3h6)*PY(JL,ic3h6)&
              & + PRR(JL,ko3terp)*PY(JL,iterp)&
              & + PRR(JL,ko3ispd)*PY(JL,iispd)
           ZXL3 = ZXL3 + PVD(JL,io3s)
           PY(JL,io3s)=PY(JL,io3s)/(1.+ZXL3*PDT)
        ENDIF
      ENDDO

IF (LHOOK) CALL DR_HOOK('TM5_DO_EBI',1,ZHOOK_HANDLE )
END SUBROUTINE TM5_DO_EBI






SUBROUTINE WETS(KIDIA, KFDIA, KLON,PDT,PTEMP,PAP,PY0,PY,PYE)
!**********************************************************************
!     
!wetS - aqueous phase chemistry of sulfur  (and other)
!programmed by Ad Jeuken (KNMI) and Frank Dentener (IMAU)
!adapted for TM5 by Maarten Krol (IMAU) 1-2002
!
!purpose
!-------
!oxidation of SO2 and uptake of other gases in the aqueous phase
!
!interface
!---------
!call wetS(PDT,T,y0,y,ye)
!PY0    initial concentration - at the end of this routine PY0 will be updated 
!       with the final concentrations 'PY' because otherwise the conc.changes due 
!       to wet chemistry will be 'forgotten' in TM5_DO_EBI. 
!PDT    chemistry timestep
!PY     concentrations at time is t
!PYE    extra fields (clouds, ....)
!   
!method
!------
!implicit solution of oxidation of SO2
!
!external
!--------
!none
!
!reference
!---------
!-
!**********************************************************************

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOM_YGFL , ONLY : NCHEM 
USE YOMLUN   , ONLY : NULOUT, NULERR 
USE TM5_CHEM_MODULE,only: nreacw,n_extra,ntlow,kso2hp,kso2o3, &
 & ilwc,iph, henry,imsa,iso4,ihno3,inh4,ih2o2,io3,iso2,inh3,ino3_a

IMPLICIT NONE

! input/output

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA , KFDIA , KLON
REAL(KIND=JPRB),intent(in)         :: PDT 
REAL(KIND=JPRB), intent(inout)     :: PY0(KLON,NCHEM)
REAL(KIND=JPRB), intent(in)        :: PTEMP(KLON)
REAL(KIND=JPRB), intent(in)        :: PAP(KLON) ! cloud cover
REAL(KIND=JPRB), intent(inout)     :: PY(KLON,NCHEM+3) 
REAL(KIND=JPRB), intent(inout)     :: PYE(KLON,n_extra)   !extra fields (temp, cc, pH)


! * LOCAL 
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

INTEGER(KIND=JPIM)     :: itemp,iter,JL
REAL(KIND=JPRB)        :: ZX1,ZX2,ZX3,Zb1,Zb2,Zso2x,Zdso2,Zdisc,Zdnh3,Zxso2o3a,Zxso2o3b
REAL(KIND=JPRB),PARAMETER :: co2=3.20e-4,rg=0.08314
REAL(KIND=JPRB),PARAMETER :: Avog = 6.02205e23
REAL(KIND=JPRB),DIMENSION(KLON) :: Zhkso2  ! Henry's constant for sulfur dioxide
REAL(KIND=JPRB),DIMENSION(KLON) :: Zhkh2o2 ! Henry's constant for hydroperoxide
REAL(KIND=JPRB),DIMENSION(KLON) :: Zhko3       ! Henry's constant for ozone
REAL(KIND=JPRB),DIMENSION(KLON) :: Zdkso2      ! Dissociation constant for SO2
REAL(KIND=JPRB),DIMENSION(KLON) :: Zdkhso3     ! Dissociation constant for HSO3-
REAL(KIND=JPRB),DIMENSION(KLON) :: Zdkh2o      ! dissociation constant water
REAL(KIND=JPRB),DIMENSION(KLON) :: Zdknh3      ! dissociation constant ammonia
REAL(KIND=JPRB),DIMENSION(KLON) :: Zhknh3      ! Henry's constant ammonia
REAL(KIND=JPRB),DIMENSION(KLON) :: Zhkco2      ! Henry's constant CO2
REAL(KIND=JPRB),DIMENSION(KLON) :: Zdkco2      ! Dissociation constant CO2
REAL(KIND=JPRB) :: Zphs4                       ! effective dissolvation of S(IV)
REAL(KIND=JPRB) :: Zphso2                      ! effective dissolvation of SO2
REAL(KIND=JPRB) :: Zphh2o2                     ! effective dissolvation of H2O2
REAL(KIND=JPRB) :: Zphozone                    ! effective dissolvation of O3
REAL(KIND=JPRB),DIMENSION(KLON) :: Zhplus      !concentration h+
REAL(KIND=JPRB) :: ZA1,ZA2,ZA,ZB,ZC,ZZ         ! help variables
REAL(KIND=JPRB) :: ZXCOV,ZXLIQ,ZXL,ZTEMP,ZRT,ZTR ! meteo
REAL(KIND=JPRB),DIMENSION(KLON,nreacw)   :: ZRW ! reaction rates
LOGICAL,DIMENSION(KLON)::  LLcloudy

! --- begin --------------------------------
IF (LHOOK) CALL DR_HOOK('WETS',0,ZHOOK_HANDLE )

!-----------------------------
! wet phase reactions
!-----------------------------


DO JL=KIDIA,KFDIA
  LLcloudy(JL)=.false.

  ! lwc is dimensionless 
  IF ((PYE(JL,ilwc) > 1e-10_JPRB).and.(PAP(JL) > 0.01_JPRB)) THEN 
    LLcloudy(JL)=.true. 
    ZTEMP=PTEMP(JL)
    ZTR=(1._JPRB/ZTEMP-1._JPRB/298_JPRB)
    ZRT=ZTEMP*rg
    ITEMP=nint(ZTEMP-float(ntlow))
    !
    ! Henry and dissociation equilibria
    !
    Zdkh2o(JL) =1.01e-14_JPRB*exp(-6706.0_JPRB *ZTR)   !h2o<=>hplus+so3--
    Zhkco2(JL) =3.4e-2_JPRB*exp(2420._JPRB*ZTR)        ! is already dimensionless
    !CMK BUG 092005 hkco2(JL) =3.4e-2*(2420.*ZTR)     ! is already dimensionless
    Zdkco2(JL) =4.5E-7_JPRB*exp(-1000._JPRB*ZTR)       !co2aq<=>hco3- + hplus
    Zhkso2(JL) =henry(iso2,itemp)*ZRT                   !dimensionless
    Zdknh3(JL) =1.8e-5_JPRB*exp(-450._JPRB*ZTR)        !nh3<=>nh4+ + OH-
    Zhknh3(JL) =henry(inh3,itemp)*ZRT                   !dimensionless
    Zhkh2o2(JL)=henry(ih2o2,itemp)*ZRT                  !dimensionless
    Zhko3(JL)  =henry(io3,itemp)*ZRT                    !dimensionless
    Zdkso2(JL) =1.7e-2_JPRB*exp(2090._JPRB*ZTR)        !so2<=>hso3m+hplus
    Zdkhso3(JL)=6.6e-8_JPRB*exp(1510._JPRB*ZTR)        !hso3m<=>so3-- + hplus
    !
    ! calculate H+ from initial sulfate, ammonium, hno3, and nh3
    ! if solution is strongly acidic no further calculations are performed
    !

    ZXL=PYE(JL,ilwc)*Avog*1e-3_JPRB/PAP(JL)
    !ZX1 is initial strong acidity from SO4 and NO3
    !
    !acidity from strong acids alone
    !  
    Zhplus(JL)=(2._JPRB*PY0(JL,iso4)+PY0(JL,imsa)-PY0(JL,inh4)+ &
       &               PY0(JL,ihno3)+PY0(JL,ino3_a))/ZXL
    Zhplus(JL)=max(Zhplus(JL),1e-20_JPRB)
 
  ENDIF
ENDDO
DO iter=1,10
  DO JL=KIDIA,KFDIA
         ! only if solution pH>4.5
       IF ( LLcloudy(JL)  ) THEN
          IF (  (Zhplus(JL) < 3e-5_JPRB) ) THEN
            ZXL=PYE(JL,ilwc)*Avog*1e-3_JPRB/PAP(JL)
            ZX1=(2._JPRB*PY0(JL,iso4)+PY0(JL,imsa)+PY0(JL,ihno3)+PY0(JL,ino3_a))/ZXL    
            !ZX2 is initial total NHx
            ZX2=(PY0(JL,inh3)+PY0(JL,inh4))/ZXL
            !ZX3 is combined dissolution and solubility const for CO2
            ZX3=Zdkco2(JL)*Zhkco2(JL)*co2 
            ZA1=Zdkh2o(JL)/Zdknh3(JL)*(1._JPRB+1._JPRB/Zhknh3(JL)) ! integration constant
            ZA2=PY0(JL,iso2)/ZXL      !initial SO2
            ZZ =ZA2/(Zhplus(JL)/Zdkso2(JL)*(1._JPRB+1._JPRB/Zhkso2(JL))+ &
              &  Zdkhso3(JL)/Zhplus(JL)+1._JPRB)
            ZA=1._JPRB+ZX2/(ZA1+Zhplus(JL))
            ZB=-ZX1-ZZ
            ZC=-ZX3-2._JPRB*Zdkhso3(JL)*ZZ
            ZZ=max(0._JPRB,(ZB*ZB-4._JPRB*ZA*ZC))
            Zhplus(JL)=max(1.e-10_JPRB,(-ZB+sqrt(ZZ))/(2._JPRB*ZA))
        ENDIF
      ENDIF
   ENDDO ! 
ENDDO  !iter
DO JL=KIDIA,KFDIA
  IF (LLcloudy(JL)) THEN
    ZTEMP=PTEMP(JL)
    ZTR=(1._JPRB/ZTEMP-1._JPRB/298_JPRB)
    ZXLIQ=PYE(JL,ilwc)/PAP(JL)
    ZXL=PYE(JL,ilwc)*Avog*1e-3_JPRB/PAP(JL)
    PYE(JL,iph)=-log10(Zhplus(JL))     ! pH for diagnostics 

    ! phase factor ratio of aqueous phase to gas phase concentration

    Zphs4   = Zhkso2(JL) *(1._JPRB+Zdkso2(JL)/Zhplus(JL)+ &
            & Zdkso2(JL)*Zdkhso3(JL)/Zhplus(JL)/Zhplus(JL))*ZXLIQ
    Zphso2  =Zhkso2(JL)  *ZXLIQ
    Zphh2o2 =Zhkh2o2(JL) *ZXLIQ
    Zphozone=Zhko3(JL)   *ZXLIQ

    ! the original rate equations could be partly in look-up table

    ZRW(JL,KSO2HP) =8e4_JPRB    *exp(-3560._JPRB*ZTR)/(0.1_JPRB+Zhplus(JL))
    ZXSO2O3A       =4.39e11_JPRB*exp(-4131._JPRB/ZTEMP)+2.56e3_JPRB*exp(-966._JPRB/ZTEMP)  !S(IV)
    ZXSO2O3B       =2.56e3_JPRB *exp(-966._JPRB /ZTEMP)/Zhplus(JL)  
    !divide by [H+]!S(IV)

    !  make rate constants dimensionless by multiplying 
    !  by (1./ZXLIQ/avo=6e20)  
    !  multiply with the fractions of concentrations residing 
    !  in the aqueous phase

    ZRW(JL,KSO2HP)=ZRW(JL,KSO2HP)/ZXL*Zphso2/(1._JPRB+Zphs4)*Zphh2o2/(1._JPRB+Zphh2o2)
    ZRW(JL,KSO2O3)=(ZXSO2O3A+ZXSO2O3B)/ZXL*Zphs4/(1._JPRB+Zphs4)*Zphozone/ &
                & (1._JPRB+Zphozone)
  ENDIF !cloudy
ENDDO ! JL LOOP


DO JL=KIDIA,KFDIA
   !
   ! only cloud chemistry if substantial amount of clouds are present 
   !
   IF (LLcloudy(JL)) THEN
      !
      ! oxidation of S(IV) by O3
      !
      Zso2x=PY0(JL,iso2)
      ZXCOV=PAP(JL)
      ZX1=min(100._JPRB,ZRW(JL,kso2o3)*PY0(JL,io3)*PDT)
      Zdso2=PY0(JL,iso2)*ZXCOV*(exp(-ZX1)-1._JPRB)
      !only applied to ZXCOV part of cloud
      Zdso2=max(-PY0(JL,io3)*ZXCOV,Zdso2)! limit to o3 availability
      PY(JL,iso2)=PY0(JL,iso2)+Zdso2 
      !NOTE CMK: paralel MPI should take care here!
      PY(JL,iso4)=PY0(JL,iso4)-Zdso2
      PY(JL,io3) =PY0(JL,io3) +Zdso2

      ZXLIQ=PYE(JL,ilwc)/PAP(JL)
      !
      ! oxidation of S(IV) by H2O2
      !
      !*** here we explicitly solve the dv: 
      !    y'=P-Q*y-R*y*y (P and Q are 0=>b3=0.)
      !
      Zso2x=PY(JL,iso2)
      IF ( Zso2x > tiny(Zso2x) ) THEN
        Zb1=ZRW(JL,kso2hp)
        Zb2=Zb1*(PY0(JL,ih2o2)-Zso2x)
        Zdisc=min(100._JPRB,sqrt(Zb2*Zb2))     ! disc is b2 for b3=0.0
        ZX1=(Zb2-Zdisc)/(-2._JPRB*Zb1)          ! in this case ZX1 =0.
        ZX2=(Zb2+Zdisc)/(-2._JPRB*Zb1)
        ZX3=(Zso2x-ZX1)/(Zso2x-ZX2)*exp(-Zdisc*PDT)
        Zso2x=(ZX1-ZX2*ZX3)/(1.-ZX3)
        Zdso2=(Zso2x-PY(JL,iso2))*ZXCOV
        Zdso2=max(Zdso2,-PY0(JL,ih2o2)*ZXCOV)
        PY(JL,iso2)  = PY(JL,iso2)+Zdso2         ! dso2 is loss of SO2 and H2O2
        PY(JL,iso4)  = PY(JL,iso4)-Zdso2
        PY(JL,ih2o2) = PY0(JL,ih2o2)+Zdso2 
      ENDIF

      !
      ! NH3 uptake in cloud droplets is limited by H2SO4 availability
      ! no HNO3 is considered at this point
      ! assume instantaneous uptake of NH3 incloud  only in cloudy part
      !
      Zdnh3=max((2._JPRB*PY(JL,iso4)+PY0(JL,imsa)-PY0(JL,inh4))*ZXCOV,0._JPRB)
      Zdnh3=max(-PY0(JL,inh3)*ZXCOV,-Zdnh3)
      PY(JL,inh3)=PY0(JL,inh3)+Zdnh3    ! dnh3 is loss of NH3  
      PY(JL,inh4)=PY0(JL,inh4)-Zdnh3

      ! Finally update PY0 concentrations
     
      
      ! Finally also update PY0 concentrations
      
      PY0(JL,inh3)=PY(JL,inh3)
      PY0(JL,inh4)=PY(JL,inh4)
      PY0(JL,iso2)=PY(JL,iso2)
      PY0(JL,iso4)=PY(JL,iso4)
      PY0(JL,io3) =PY(JL,io3)
      PY0(JL,ih2o2)=PY(JL,ih2o2)

   ENDIF     !cloudy
ENDDO 


IF (LHOOK) CALL DR_HOOK('WETS',1,ZHOOK_HANDLE )
END SUBROUTINE WETS


