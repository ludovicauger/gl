SUBROUTINE M7_INTERFACE &
  &( KIDIA, KFDIA, KLON, KLEV, KTRACER,&  ! ECMWF IFS indices 
  &  PAPP1, PAPHP1,                    &  !   "   thermodynamics
  &  PTP1,                             &  !   "     "
  &  PQP1,                             &  !   "     " 
  &  PACLC,                            &  !   "   cloud
  &  PTSPHY,                           &  !   "   time-step
  &  PCEN , PTENC,                     &  !   "   tracers and tendencies
  &  PAERODDF,                         &  !   "   2D flux diagnostics
  &  PAEROU1,PAEROU2,PAEROU3,PAEROU4,  &  !   various diagnostic fields
  &  PAEROU5,PAEROU6,PAEROU7,PAEROU8   ) 
!
  !**** *m7_interface*  serves as interface between m7 and ECMWF IFS  
  !      Authors:
  !      --------
  !      J. Feichter and J. Wilson                         may  1997
  !      Adopted to m7 by J. Feichter and E. Vignati       oct. 2000
  !      P. Stier                                               2001
  !      Purpose:
  !      --------
  !      This routine serves as interface between ECMWF IFS and m7. 
  !**    Interface:
  !      ----------
  !      *m7_interface*   is called from   *callpar*
  !      Method:
  !      -------
  !      The interface takes the mixing ratios of the compounds (xtm1) at
  !      the time t-dt, adds the tendencies (xte) of the preceeding proceses,
  !      converts the units and hands them over to m7. 
  !      After the call of m7 the returning concentrations are reconverted
  !      to mixing ratios, the tendencies of the mixing ratios are calculated
  !      and handed over to the IFS.
  !  Modifications:
  !  --------------
  !  20100101: JJMorcrette, Adaptation to ECMWF IFS 
  !     (i.e., JPRB, JPIM, a bit of DOCTOR naming, replacement of initializing modules 
  !     by modules plus set-up routines).     
  !     Main modification concerns the handling the aerosol arrays using the GFL.
  !     Instead of the original pointers, the 18 aerosol masses, the 7 aerosol number 
  !     concentrations, the 3 sulphur precursors are transported by the GFL. 
  !     To be consistent with the original ECHAM-M7 scheme, 4 gases are not advected but 
  !     are accessible as tracers, and 4 pseudo-tracers (not in the GFL) are used to 
  !     information on water vapour on the 4 modes corresponding to soluble constituents.
  !     The above defines the order in which the YAERO fields are filled when M7 is used.
  !     At the end, vertically integrated quantities are computed (as in M7's "xt_burden")

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
 
!  USE mo_geoloc,         ONLY: gboxarea_2d
!  USE mo_time_control,   ONLY: time_step_len
!  USE mo_convect_tables, ONLY: tlucuaw, jptlucu1, jptlucu2
!  USE mo_exception,      ONLY: finish
!  USE mo_doctor,         ONLY: NERR

USE YOMCST   , ONLY : RD    , RG    , RLSTT , RLVTT , RTT
!USE YOMLUN   , ONLY : NULOUT
USE YOM_YGFL , ONLY : YGFL
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
 & R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,&
 & RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE    ,RTICECU  ,&
 & RTWAT_RTICE_R      ,RTWAT_RTICECU_R    ,RVTMP2
USE YO_AERO_M7, ONLY : LSNUCL, LSCOAG , LSCOND , LMASS_DIAG &
  & ,         NAERMOD, NMOD   , NSS   , NSOL  ,                 NM7AER &
  & , ISO4NS, ISO4KS , ISO4AS , ISO4CS, IBCKS , IBCAS , IBCCS , IBCKI  & 
  & , IOCKS , IOCAS  , IOCCS  , IOCKI , ISSAS , ISSCS &
  & , IDUAS , IDUCS  , IDUAI  , IDUCI , INUCS , IAITS , IACCS , ICOAS  &
  & , IAITI , IACCI  , ICOAI                                           &
  & , CTRAC  
USE YO_AERO_TRAC, ONLY :            IDT_SO2  , IDT_SO4              & ! mass mixing ratio dms, so2, so4
  &                    , idt_ms4ns, idt_ms4ks, idt_ms4as, idt_ms4cs & ! mass mixing ratio sulfate 
  &                    , idt_mbcki, idt_mbcks, idt_mbcas, idt_mbccs & ! mass mixing ratio black carbon
  &                    , idt_mocki, idt_mocks, idt_mocas, idt_moccs & ! mass mixing ratio organic carbon
  &                    , idt_mssas, idt_msscs                       & ! mass mixing ratio seasalt
  &                    , idt_mduai, idt_mduas, idt_mduci, idt_mducs & ! mass mixing ratio dust
  &                    , idt_mwans, idt_mwaks, idt_mwaas, idt_mwacs & ! mass mixing ratio aerosol water
  &                    , idt_nns  , idt_nki  , idt_nks  , idt_nai   & ! number mixing ratio      
  &                    , idt_nas  , idt_nci  , idt_ncs                ! number mixing ratio
USE YOEAEROP , ONLY : ALF_SU, ALF_OM, ALF_DD, ALF_SS, ALF_BC 
USE YOEAERSNK, ONLY : YREAERSNK


  IMPLICIT NONE 

  !--- Parameter list:
  !  zww = aerosol water content for each mode [kg(water) m-3(air)]
  !  zdz = layer thickness for conversions for diagnostics [m]
  
  ! Parameters:

!!INTEGER(KIND=JPIM),INTENT(IN) :: kidia, kfdia, klon, klev, ktrac, krow
INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA, KFDIA, KLON, KLEV, KTRACER

REAL(KIND=JPRB),INTENT(IN) :: PTSPHY

REAL(KIND=JPRB),INTENT(IN) :: PAPP1(KLON ,KLEV),         PACLC(KLON ,KLEV),&
  &                           PTP1(KLON ,KLEV),          PQP1(KLON ,KLEV)
!!  &                           ptm1(klon ,klev),          ptte(klon ,klev), &
!!  &                           pqm1(klon ,klev),          pqte(klon ,klev)

REAL(KIND=JPRB),INTENT(IN) :: PAPHP1(KLON ,KLEV+1)

!REAL(KIND=JPRB),INTENT(INOUT) :: pxtm1(klon ,klev,ktrac)
!REAL(KIND=JPRB),INTENT(OUT):: pxtte(klon ,klev,ktrac)
REAL(KIND=JPRB),INTENT(INOUT) :: PCEN (KLON ,KLEV,KTRACER)
REAL(KIND=JPRB),INTENT(OUT)   :: PTENC(KLON ,KLEV,KTRACER)

REAL(KIND=JPRB),INTENT(INOUT) :: PAERODDF(KLON,YGFL%NACTAERO,8)
REAL(KIND=JPRB),INTENT(INOUT) :: PAEROU1(KLON,KLEV), PAEROU2(KLON,KLEV), PAEROU3(KLON,KLEV), PAEROU4(KLON,KLEV) 
REAL(KIND=JPRB),INTENT(INOUT) :: PAEROU5(KLON,KLEV), PAEROU6(KLON,KLEV), PAEROU7(KLON,KLEV), PAEROU8(KLON,KLEV)

REAL(KIND=JPRB) :: ZXTM1(KLON ,KLEV,NM7AER)
REAL(KIND=JPRB) :: ZXTTE(KLON ,KLEV,NM7AER)
REAL(KIND=JPRB) :: ZXTP1(KLON ,KLEV,NM7AER), ZTOTMSS(KLON ,NM7AER)
REAL(KIND=JPRB) :: ZFAERNG(KLON,KLEV+1,NM7AER)

  ! Streams and stream elements:

!REAL(KIND=JPRB),        POINTER :: rdry_p(:,:,:)
!REAL(KIND=JPRB),        POINTER :: rwet_p(:,:,:)
!REAL(KIND=JPRB),        POINTER :: densaer_p(:,:,:)

REAL(KIND=JPRB) :: ZRDRY(KLON,KLEV,NMOD)
REAL(KIND=JPRB) :: ZRWET(KLON,KLEV,NMOD)
REAL(KIND=JPRB) :: ZDENSAER(KLON,KLEV,NMOD)

  ! Local variables:

INTEGER(KIND=JPIM) :: JL,JK,JMOD,ILEVP1, ISHFTAER, IAEM7BEG, IAEM7END, ISTO1, ISTO2, ITRACM7
INTEGER(KIND=JPIM) :: JAER, JTAB

REAL(KIND=JPRB) :: ZTMST, ZQTMST, ZQP1, ZQSP1, ZQP1_AMB

!! REAL(KIND=JPRB) :: ZALFA, ZCOR, ZEW, ZFOEEW, ZFOEEWI, ZFOEEWL, ZQMAX, ZQS, ZTARG
REAL(KIND=JPRB) :: ZALFA, ZCOR, ZFOEEW, ZFOEEWL, ZQMAX, ZQS, ZTARG

REAL(KIND=JPRB) :: ZFAC,                       ZQFAC,                   &
  &                ZFACM,                      ZQFACM,                  &
  &                ZFACN,                      ZQFACN,                  &
  &                ZRHOFACM,                   ZQRHOFACM,               &
  &                ZRHOFACN,                   ZQRHOFACN,               & 
  &                ZRHOFAC,                    ZQRHOFAC,                &
  &                ZEPS,                       ZACLC

REAL(KIND=JPRB) :: ZMASS_PRE(5),               ZMASS_POST(5)

!!nodiag  REAL(KIND=JPRB) :: zgboxarea(klon )

REAL(KIND=JPRB) :: ZGSO4(KLON ,KLEV),          ZGSO2(KLON ,KLEV),       &
  &                ZTP1(KLON ,KLEV),           ZRHOA(KLON ,KLEV),       &
  &                ZRELHUM(KLON ,KLEV),        ZDPG(KLON ,KLEV),        &
  &                ZDZ(KLON ,KLEV)

REAL(KIND=JPRB) :: ZAERML(KLON ,KLEV,NAERMOD), ZAERNL(KLON ,KLEV,NMOD), &
  &                ZM6RP(KLON ,KLEV,NMOD),     ZM6DRY(KLON ,KLEV,NSOL), &
  &                ZRHOP(KLON ,KLEV,NMOD),     ZWW(KLON ,KLEV,NMOD)

INTEGER(KIND=JPIM) :: IRH(KLON ,KLEV), IRHH(KLON), IRRH, IWAVL
REAL(KIND=JPRB) :: ZOPDEPTH(KLON ,8), ZOPTHICK(KLON ,KLEV,8)

REAL(KIND=JPRB) :: ZALF_SU, ZALF_BC, ZALF_OM, ZALF_SS, ZALF_DD         


!LOGICAL :: lmass_diag, loabort(5)=.FALSE.
LOGICAL :: LOABORT(5)=.FALSE.

!!! #include "xt_borrow.intfb.h"
#include "m7_negat.intfb.h"
#include "m7.intfb.h"
!!! #include "abor1.intfb.h"
#include "m7_aero_prop.intfb.h"
#include "m7_sedimentation.intfb.h"


#include "fcttre.func.h"

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('M7_INTERFACE',0,ZHOOK_HANDLE)
ASSOCIATE(NACTAERO=>YGFL%NACTAERO, NGHG=>YGFL%NGHG, NTRAC=>YGFL%NTRAC, &
 & RRHTAB=>YREAERSNK%RRHTAB)



!*      0.5  PREPARATORY WORK
!            ----------------

ISHFTAER=0
DO JAER=1,NGHG
  ISHFTAER=ISHFTAER+1
ENDDO
DO JAER=1,NTRAC
  ISHFTAER=ISHFTAER+1
ENDDO
IAEM7BEG=ISHFTAER+1
IAEM7END=ISHFTAER+NM7AER

ITRACM7=NAERMOD+NMOD

ZXTM1(KIDIA:KFDIA, 1:KLEV, 1:NM7AER) = &
  &   PCEN (KIDIA:KFDIA, 1:KLEV, IAEM7BEG:IAEM7END)
ZXTTE(KIDIA:KFDIA, 1:KLEV, 1:NM7AER) = &
  &   PTENC(KIDIA:KFDIA, 1:KLEV, IAEM7BEG:IAEM7END)


  !--- 0. Initialisations: -----------------------------------------------

  ZMASS_PRE  = 0._JPRB
  ZMASS_POST = 0._JPRB

  ZQMAX = 0.5_JPRB

  ZTMST  = PTSPHY
  ZQTMST = 1._JPRB/PTSPHY

  ZEPS=1.E-10_JPRB

  ILEVP1=KLEV+1

  !--- Mass conserving correction of negative tracer values:

!  CALL xt_borrow(kproma, klon ,  klev,  ilevp1, ktrac, krow, &
!    &            papp1,  paphp1,                             &
!    &            zxtm1,  zxtte                               )

  CALL M7_NEGAT & 
    &( KIDIA , KFDIA, KLON  , KLEV, NM7AER, &
    &  PTSPHY, &
    &  ZXTM1 , ZXTTE, PAPHP1, &
    &  ZFAERNG &
    &)

ISTO1=1
ISTO2=ITRACM7
PAEROU7(KIDIA:KFDIA,ISTO1:ISTO2)=ZFAERNG(KIDIA:KFDIA,KLEV+1,1:ITRACM7)

  !--- 1. Calculate necessary parameters:---------------------------------

  !--- Factor to transform mass sulfur in kg into molecules per kg:

  ZFACM  = 6.022E+20_JPRB/32._JPRB

  !--- Factor to transform kg into micro gram:

  ZFAC   = 1.E09_JPRB

  !--- Factor to transform N/m**3 into N/cm**3:

  ZFACN  = 1.0E-06_JPRB

  ZQFAC  = 1.0_JPRB/ZFAC
  ZQFACM = 1.0_JPRB/ZFACM
  ZQFACN = 1.0_JPRB/ZFACN

  !--- 2) Calculate ambient properties: ----------------------------------

  DO JK=1,KLEV
     DO  JL=KIDIA,KFDIA

!!        zqp1        =pqm1(jl,jk) +pqte(jl,jk) *ztmst
!!        ztp1(jl,jk) =ptm1(jl,jk) +ptte(jl,jk) *ztmst
        ZQP1        =PQP1(JL,JK)
        ZTP1(JL,JK) =PTP1(JL,JK)

        !--- 2.1) Calculate air density:
        !         (currently neglects volume occupied by liquid and ice water => physc)

        ZRHOA(JL,JK)=PAPP1(JL,JK)/(ZTP1(JL,JK)*RD*(1._JPRB+RVTMP2*ZQP1))

        !--- 2.2) New calculation of the relative humidity:
        !         Only with respect to water.

!        it          = NINT(ztp1(jl,jk)*1000._JPRB)
!        it = MAX(MIN(it,jptlucu2),jptlucu1)
!
!        zqsp1       = tlucuaw(it)/papp1(jl,jk)
!        zqsp1       = MIN(zqsp1,0.5_JPRB)
!        zqsp1       = zqsp1/(1._JPRB-RVTMP2*zqsp1)

        ZTARG=ZTP1(JL,JK)
        ZALFA = FOEALFA(ZTARG)

        ZFOEEWL = R2ES*EXP(R3LES*(ZTARG-RTT)/(ZTARG-R4LES))
!        ZFOEEWI = R2ES*EXP(R3IES*(ZTARG-RTT)/(ZTARG-R4IES))
!        ZFOEEW = ZALFA*ZFOEEWL+(1.0_JPRB-ZALFA)*ZFOEEWI
        ZFOEEW=ZFOEEWL   !   Only with respect to water.

        ZQS    = ZFOEEW/PAPP1(JL,JK)
        IF (ZQS > ZQMAX) THEN
          ZQS=ZQMAX
        ENDIF
        ZCOR = 1.0_JPRB/(1.0_JPRB-RVTMP2*ZQS)
        ZQSP1= ZQS*ZCOR

        ZACLC=MIN(PACLC(JL,JK),1.0_JPRB-ZEPS)

        ZQP1_AMB=MAX( 0.0_JPRB , (ZQP1-ZQSP1*ZACLC)/(1._JPRB-ZACLC) )

        ZRELHUM(JL,JK)=ZQP1_AMB/ZQSP1
!-- replaced from original M7
!       zrelhum(jl,jk)=zqp1 / zqsp1

        ZRELHUM(JL,JK)=MAX(0.0_JPRB,MIN(ZRELHUM(JL,JK),1.0_JPRB))

        !--- Air mass auxiliary variable:

        ZDPG(JL,JK)=(PAPHP1(JL,JK+1)-PAPHP1(JL,JK))/RG

        !--- Layer thickness zdz=dp/(rho*rg) [m]:

        ZDZ(JL,JK)=ZDPG(JL,JK)/ZRHOA(JL,JK)

     ENDDO
!ham_ps:changed position to suppress loop-fusion on NEC-SX6
!!JJ     relhum(kidia:kfdia,jk,krow)=zrelhum(kidia:kfdia,jk)

  ENDDO

  !--- 3) Convert units and add the tendencies of preceeding proceses: ----
  !       Transform:
  !         - mass of sulfur species from [mass(S)/mass(air)]
  !           into [molecules/cm+3]
  !         - mass of all other species into micro-gram/cubic-meter
  !         - particle numbers are transformed from [N/kg(air)]
  !           into [N/cm+3]
  !
  !--- 3.1 Gases:

  DO JK=1,KLEV
     DO JL=KIDIA,KFDIA

        !--- Calculate auxiliary factors:

        ZRHOFAC =ZRHOA(JL,JK)*ZFAC
        ZRHOFACM=ZRHOA(JL,JK)*ZFACM
        ZRHOFACN=ZRHOA(JL,JK)*ZFACN

        !--- 3.1 Gases:

        ZGSO2(JL,JK)=ZRHOFACM*(ZXTM1(JL,JK,IDT_SO2)+ZXTTE(JL,JK,IDT_SO2)*ZTMST)
        ZGSO4(JL,JK)=ZRHOFACM*(ZXTM1(JL,JK,IDT_SO4)+ZXTTE(JL,JK,IDT_SO4)*ZTMST)

        !--- 3.2 Particle mass:

        !--- 3.2.1) Sulfate mass:

        ZAERML(JL,JK,ISO4NS)=ZRHOFACM*(ZXTM1(JL,JK,IDT_MS4NS)+ZXTTE(JL,JK,IDT_MS4NS)*ZTMST)
        ZAERML(JL,JK,ISO4KS)=ZRHOFACM*(ZXTM1(JL,JK,IDT_MS4KS)+ZXTTE(JL,JK,IDT_MS4KS)*ZTMST)
        ZAERML(JL,JK,ISO4AS)=ZRHOFACM*(ZXTM1(JL,JK,IDT_MS4AS)+ZXTTE(JL,JK,IDT_MS4AS)*ZTMST)
        ZAERML(JL,JK,ISO4CS)=ZRHOFACM*(ZXTM1(JL,JK,IDT_MS4CS)+ZXTTE(JL,JK,IDT_MS4CS)*ZTMST)
        
        !--- 3.2.2) Black Carbon:

        ZAERML(JL,JK,IBCKS)=ZRHOFAC*(ZXTM1(JL,JK,IDT_MBCKS)+ZXTTE(JL,JK,IDT_MBCKS)*ZTMST)
        ZAERML(JL,JK,IBCAS)=ZRHOFAC*(ZXTM1(JL,JK,IDT_MBCAS)+ZXTTE(JL,JK,IDT_MBCAS)*ZTMST)
        ZAERML(JL,JK,IBCCS)=ZRHOFAC*(ZXTM1(JL,JK,IDT_MBCCS)+ZXTTE(JL,JK,IDT_MBCCS)*ZTMST)
        ZAERML(JL,JK,IBCKI)=ZRHOFAC*(ZXTM1(JL,JK,IDT_MBCKI)+ZXTTE(JL,JK,IDT_MBCKI)*ZTMST)

        !--- 3.2.3) Organic Carbon:

        ZAERML(JL,JK,IOCKS)=ZRHOFAC*(ZXTM1(JL,JK,IDT_MOCKS)+ZXTTE(JL,JK,IDT_MOCKS)*ZTMST)
        ZAERML(JL,JK,IOCAS)=ZRHOFAC*(ZXTM1(JL,JK,IDT_MOCAS)+ZXTTE(JL,JK,IDT_MOCAS)*ZTMST)
        ZAERML(JL,JK,IOCCS)=ZRHOFAC*(ZXTM1(JL,JK,IDT_MOCCS)+ZXTTE(JL,JK,IDT_MOCCS)*ZTMST)
        ZAERML(JL,JK,IOCKI)=ZRHOFAC*(ZXTM1(JL,JK,IDT_MOCKI)+ZXTTE(JL,JK,IDT_MOCKI)*ZTMST)

        !--- 3.2.4) Sea Salt:

        ZAERML(JL,JK,ISSAS)=ZRHOFAC*(ZXTM1(JL,JK,IDT_MSSAS)+ZXTTE(JL,JK,IDT_MSSAS)*ZTMST)
        ZAERML(JL,JK,ISSCS)=ZRHOFAC*(ZXTM1(JL,JK,IDT_MSSCS)+ZXTTE(JL,JK,IDT_MSSCS)*ZTMST)

        !--- 3.2.5) Dust:

        ZAERML(JL,JK,IDUAS)=ZRHOFAC*(ZXTM1(JL,JK,IDT_MDUAS)+ZXTTE(JL,JK,IDT_MDUAS)*ZTMST)
        ZAERML(JL,JK,IDUCS)=ZRHOFAC*(ZXTM1(JL,JK,IDT_MDUCS)+ZXTTE(JL,JK,IDT_MDUCS)*ZTMST)
        ZAERML(JL,JK,IDUAI)=ZRHOFAC*(ZXTM1(JL,JK,IDT_MDUAI)+ZXTTE(JL,JK,IDT_MDUAI)*ZTMST)
        ZAERML(JL,JK,IDUCI)=ZRHOFAC*(ZXTM1(JL,JK,IDT_MDUCI)+ZXTTE(JL,JK,IDT_MDUCI)*ZTMST)

        !--- 3.3) Particle numbers:

        ZAERNL(JL,JK,INUCS)=ZRHOFACN*(ZXTM1(JL,JK,IDT_NNS)+ZXTTE(JL,JK,IDT_NNS)*ZTMST)
        ZAERNL(JL,JK,IAITS)=ZRHOFACN*(ZXTM1(JL,JK,IDT_NKS)+ZXTTE(JL,JK,IDT_NKS)*ZTMST)
        ZAERNL(JL,JK,IACCS)=ZRHOFACN*(ZXTM1(JL,JK,IDT_NAS)+ZXTTE(JL,JK,IDT_NAS)*ZTMST)
        ZAERNL(JL,JK,ICOAS)=ZRHOFACN*(ZXTM1(JL,JK,IDT_NCS)+ZXTTE(JL,JK,IDT_NCS)*ZTMST)
        ZAERNL(JL,JK,IAITI)=ZRHOFACN*(ZXTM1(JL,JK,IDT_NKI)+ZXTTE(JL,JK,IDT_NKI)*ZTMST)
        ZAERNL(JL,JK,IACCI)=ZRHOFACN*(ZXTM1(JL,JK,IDT_NAI)+ZXTTE(JL,JK,IDT_NAI)*ZTMST)
        ZAERNL(JL,JK,ICOAI)=ZRHOFACN*(ZXTM1(JL,JK,IDT_NCI)+ZXTTE(JL,JK,IDT_NCI)*ZTMST)

     ENDDO
  ENDDO

  !--- Discard potential remaining negative values:

  ZGSO2(KIDIA:KFDIA,:)=MAX(ZGSO2(KIDIA:KFDIA,:),0._JPRB)
  ZGSO4(KIDIA:KFDIA,:)=MAX(ZGSO4(KIDIA:KFDIA,:),0._JPRB)

  ZAERML(KIDIA:KFDIA,:,:)=MAX(ZAERML(KIDIA:KFDIA,:,:),0._JPRB)
  ZAERNL(KIDIA:KFDIA,:,:)=MAX(ZAERNL(KIDIA:KFDIA,:,:),0._JPRB)

  !--- Sum total mass of all compounds for mass diagnostics:
        
!no_diag  IF(lmass_diag) CALL sum_mass(kidia, kfdia, klon, zmass_pre)


  !--- 4) Call of m7: -----------------------------------------------------

  CALL M7(KIDIA, KFDIA,   KLON,   KLEV,   &  ! ECMWF indices
    &     PAPP1, ZRELHUM, ZTP1,   ZDZ,    &  !   "   thermodynamics
    &     ZGSO4, ZGSO2,   ZAERML, ZAERNL, &  !  M7   tracers
    &     ZM6RP, ZM6DRY,  ZRHOP,  ZWW      ) !   "   aerosol properties 

  !--- 5) Reconvert masses and numbers into mixing ratios, other ----------
  !       quantities to SI units and calculate the tendencies (xtte):
  !

  DO JK=1,KLEV
     DO JL=KIDIA,KFDIA

        ZQRHOFAC=ZQFAC/ZRHOA(JL,JK)
        ZQRHOFACM=ZQFACM/ZRHOA(JL,JK)
        ZQRHOFACN=ZQFACN/ZRHOA(JL,JK)

        !--- 5.1 Gases:

        ZXTTE(JL,JK,IDT_SO2)=(ZGSO2(JL,JK)*ZQRHOFACM-ZXTM1(JL,JK,IDT_SO2))*ZQTMST
        ZXTTE(JL,JK,IDT_SO4)=(ZGSO4(JL,JK)*ZQRHOFACM-ZXTM1(JL,JK,IDT_SO4))*ZQTMST

        !--- 5.2) Particle mass:
        
        !--- 5.2.1) Sulfate mass:
        
        ZXTTE(JL,JK,IDT_MS4NS)=(ZAERML(JL,JK,ISO4NS)*ZQRHOFACM-ZXTM1(JL,JK,IDT_MS4NS))*ZQTMST
        ZXTTE(JL,JK,IDT_MS4KS)=(ZAERML(JL,JK,ISO4KS)*ZQRHOFACM-ZXTM1(JL,JK,IDT_MS4KS))*ZQTMST
        ZXTTE(JL,JK,IDT_MS4AS)=(ZAERML(JL,JK,ISO4AS)*ZQRHOFACM-ZXTM1(JL,JK,IDT_MS4AS))*ZQTMST
        ZXTTE(JL,JK,IDT_MS4CS)=(ZAERML(JL,JK,ISO4CS)*ZQRHOFACM-ZXTM1(JL,JK,IDT_MS4CS))*ZQTMST

        !--- 5.2.2) Black Carbon:

        ZXTTE(JL,JK,IDT_MBCKS)=(ZAERML(JL,JK,IBCKS)*ZQRHOFAC-ZXTM1(JL,JK,IDT_MBCKS))*ZQTMST
        ZXTTE(JL,JK,IDT_MBCAS)=(ZAERML(JL,JK,IBCAS)*ZQRHOFAC-ZXTM1(JL,JK,IDT_MBCAS))*ZQTMST
        ZXTTE(JL,JK,IDT_MBCCS)=(ZAERML(JL,JK,IBCCS)*ZQRHOFAC-ZXTM1(JL,JK,IDT_MBCCS))*ZQTMST
        ZXTTE(JL,JK,IDT_MBCKI)=(ZAERML(JL,JK,IBCKI)*ZQRHOFAC-ZXTM1(JL,JK,IDT_MBCKI))*ZQTMST

        !--- 5.2.3) Organic Carbon:

        ZXTTE(JL,JK,IDT_MOCKS)=(ZAERML(JL,JK,IOCKS)*ZQRHOFAC-ZXTM1(JL,JK,IDT_MOCKS))*ZQTMST
        ZXTTE(JL,JK,IDT_MOCAS)=(ZAERML(JL,JK,IOCAS)*ZQRHOFAC-ZXTM1(JL,JK,IDT_MOCAS))*ZQTMST
        ZXTTE(JL,JK,IDT_MOCCS)=(ZAERML(JL,JK,IOCCS)*ZQRHOFAC-ZXTM1(JL,JK,IDT_MOCCS))*ZQTMST
        ZXTTE(JL,JK,IDT_MOCKI)=(ZAERML(JL,JK,IOCKI)*ZQRHOFAC-ZXTM1(JL,JK,IDT_MOCKI))*ZQTMST

        !--- 5.2.4) Sea Salt:

        ZXTTE(JL,JK,IDT_MSSAS)=(ZAERML(JL,JK,ISSAS)*ZQRHOFAC-ZXTM1(JL,JK,IDT_MSSAS))*ZQTMST
        ZXTTE(JL,JK,IDT_MSSCS)=(ZAERML(JL,JK,ISSCS)*ZQRHOFAC-ZXTM1(JL,JK,IDT_MSSCS))*ZQTMST

        !--- 5.2.5) Dust:

        ZXTTE(JL,JK,IDT_MDUAS)=(ZAERML(JL,JK,IDUAS)*ZQRHOFAC-ZXTM1(JL,JK,IDT_MDUAS))*ZQTMST
        ZXTTE(JL,JK,IDT_MDUCS)=(ZAERML(JL,JK,IDUCS)*ZQRHOFAC-ZXTM1(JL,JK,IDT_MDUCS))*ZQTMST
        ZXTTE(JL,JK,IDT_MDUAI)=(ZAERML(JL,JK,IDUAI)*ZQRHOFAC-ZXTM1(JL,JK,IDT_MDUAI))*ZQTMST
        ZXTTE(JL,JK,IDT_MDUCI)=(ZAERML(JL,JK,IDUCI)*ZQRHOFAC-ZXTM1(JL,JK,IDT_MDUCI))*ZQTMST

        !--- 5.3 Particle numbers:

        ZXTTE(JL,JK,IDT_NNS)=(ZAERNL(JL,JK,INUCS)*ZQRHOFACN-ZXTM1(JL,JK,IDT_NNS))*ZQTMST
        ZXTTE(JL,JK,IDT_NKS)=(ZAERNL(JL,JK,IAITS)*ZQRHOFACN-ZXTM1(JL,JK,IDT_NKS))*ZQTMST
        ZXTTE(JL,JK,IDT_NAS)=(ZAERNL(JL,JK,IACCS)*ZQRHOFACN-ZXTM1(JL,JK,IDT_NAS))*ZQTMST
        ZXTTE(JL,JK,IDT_NCS)=(ZAERNL(JL,JK,ICOAS)*ZQRHOFACN-ZXTM1(JL,JK,IDT_NCS))*ZQTMST
        ZXTTE(JL,JK,IDT_NKI)=(ZAERNL(JL,JK,IAITI)*ZQRHOFACN-ZXTM1(JL,JK,IDT_NKI))*ZQTMST
        ZXTTE(JL,JK,IDT_NAI)=(ZAERNL(JL,JK,IACCI)*ZQRHOFACN-ZXTM1(JL,JK,IDT_NAI))*ZQTMST
        ZXTTE(JL,JK,IDT_NCI)=(ZAERNL(JL,JK,ICOAI)*ZQRHOFACN-ZXTM1(JL,JK,IDT_NCI))*ZQTMST

     ENDDO
  ENDDO

  !--- 6) Convert M7 quantities to SI units and store in streams:

!  DO jmod=1, nmod
!
!     rdry_p    => rdry(jmod)%ptr
!     rwet_p    => rwet(jmod)%ptr
!     densaer_p => densaer(jmod)%ptr
!
!     !--- Mean mode density from [g/cm3] to [kg/m3]:
!     
!     densaer_p(kidia:kfdia,:,krow)=zrhop(kidia:kfdia,:,jmod)*1.E3_JPRB
!
!     !--- Ambient Count Median Radius from [cm] to [m]:
!
!     rwet_p(kidia:kfdia,:,krow)=zm6rp(kidia:kfdia,:,jmod)/100._JPRB
!
!     !--- Dry Count Median Radius from [cm] to [m]:
!
!     IF (nmod <=nsol) THEN 
!        rdry_p(kidia:kfdia,:,krow)=zm6dry(kidia:kfdia,:,jmod)/100._JPRB
!     ELSE
!        rdry_p(kidia:kfdia,:,krow)=zm6rp(kidia:kfdia,:,jmod)/100._JPRB
!     ENDIF
!
!  ENDDO


  DO JMOD=1, NMOD 
     !--- Mean mode density from [g/cm3] to [kg/m3]:
     
     ZDENSAER(KIDIA:KFDIA,:,JMOD)=ZRHOP(KIDIA:KFDIA,:,JMOD)*1.E3_JPRB

     !--- Ambient Count Median Radius from [cm] to [m]:

     ZRWET(KIDIA:KFDIA,:,JMOD)=ZM6RP(KIDIA:KFDIA,:,JMOD)/100._JPRB

     !--- Dry Count Median Radius from [cm] to [m]:

     IF (NMOD <=NSOL) THEN 
        ZRDRY(KIDIA:KFDIA,:,JMOD)=ZM6DRY(KIDIA:KFDIA,:,JMOD)/100._JPRB
     ELSE
        ZRDRY(KIDIA:KFDIA,:,JMOD)=ZM6RP(KIDIA:KFDIA,:,JMOD)/100._JPRB
     ENDIF

  ENDDO

  !--- Store diagnostic aerosol properties in pseudo-tracers:

  ZXTM1(KIDIA:KFDIA,:,IDT_MWANS)=ZWW(KIDIA:KFDIA,:,1)/ZRHOA(KIDIA:KFDIA,:)
  ZXTM1(KIDIA:KFDIA,:,IDT_MWAKS)=ZWW(KIDIA:KFDIA,:,2)/ZRHOA(KIDIA:KFDIA,:)
  ZXTM1(KIDIA:KFDIA,:,IDT_MWAAS)=ZWW(KIDIA:KFDIA,:,3)/ZRHOA(KIDIA:KFDIA,:)
  ZXTM1(KIDIA:KFDIA,:,IDT_MWACS)=ZWW(KIDIA:KFDIA,:,4)/ZRHOA(KIDIA:KFDIA,:)


!-------------------------------------------------------------------------------

!*      7.   APPLY SEDIMENTATION
!            -------------------

  CALL M7_AERO_PROP &
    &( KIDIA   , KFDIA , KLON, KLEV, & ! ECMWF indices
    &  ZXTM1   , ZXTTE ,             & !   "   tracers
    &  ZDENSAER, ZRWET ,             & !
    &  PTSPHY                        &
    &)

  CALL M7_SEDIMENTATION &
    &( KIDIA   , KFDIA , KLON, KLEV, & ! ECMWF indices
    &  ZXTM1   , ZXTTE ,             & !   "   tracers
    &  PTP1    ,                     & !   "   temperature
    &  PQP1    ,                     & !   "   humidity
    &  PAPP1   , PAPHP1,             & !   "   pressure (full/half levels)
    &  ZRHOA   , ZDENSAER, ZRWET,    & !
    &  PTSPHY  , PAERODDF            &
    &)

ISTO1=30+1
ISTO2=30+ITRACM7
PAEROU7(KIDIA:KFDIA,ISTO1:ISTO2)=PAERODDF(KIDIA:KFDIA,1:ITRACM7,3)

!-------------------------------------------------------------------------------

!*      8.   APPLY MASS/NUMBER CONSERVING CORRECTION OF NEGATIVE AEROSOL VALUES
!            ------------------------------------------------------------------

!  CALL m7_negat & 
!    &( kidia , kfdia, klon  , klev, nm7aer, &
!    &  PTSPHY, &
!    &  ZXTM1 , ZXTTE, paphp1, &
!    &  ZFAERNG &
!    &)

!-------------------------------------------------------------------------------

!*      9.   PUT BACK THE M7 INFORMATION IN THE RELEVANT GFL FIELDS
!            ------------------------------------------------------

PCEN (KIDIA:KFDIA, 1:KLEV, IAEM7BEG:IAEM7END) = ZXTM1(KIDIA:KFDIA, 1:KLEV, 1:NM7AER)
PTENC(KIDIA:KFDIA, 1:KLEV, IAEM7BEG:IAEM7END) = ZXTTE(KIDIA:KFDIA, 1:KLEV, 1:NM7AER)



  !--- 7.1) Perform mass conservation check: 

LMASS_DIAG=.FALSE.
!  IF(lmass_diag) THEN
!
!     !--- Sum total mass of all compounds for mass diagnostics:
!
!!no_diag     CALL sum_mass(zmass_post)
!
!     !--- Perform mass conservation check:
!
!     DO jc=1, 5
!
!        IF( ABS(zmass_pre(jc)-zmass_post(jc)) > 0.100_JPRB*ABS(MAX(zmass_pre(jc),zmass_post(jc)))) THEN
!
!           WRITE(NULERR,*) 'm7_interface: m7 violates the mass conservation for compound number = ', jc, ">10%"
!
!           IF (MAX(zmass_pre(jc),zmass_post(jc)) >0._JPRB) THEN
!              WRITE(NULERR,*) '              change in mass : ', &
!                            (zmass_post(jc)-zmass_pre(jc))/MAX(zmass_pre(jc),zmass_post(jc))*100._JPRB,"%"
!           ELSE
!              WRITE(NULERR,*) '              change in mass : ', &
!                            zmass_post(jc)-zmass_pre(jc)
!           ENDIF
!
!           loabort(jc)=.TRUE.        
!        
!        ELSE IF( ABS(zmass_pre(jc)-zmass_post(jc)) > 0.010_JPRB*ABS(MAX(zmass_pre(jc),zmass_post(jc)))) THEN
!
!           WRITE(NULERR,*) 'm7_interface: m7 violates the mass conservation for compound number = ', jc, ">1%"
!
!           IF (MAX(zmass_pre(jc),zmass_post(jc)) >0._JPRB) THEN
!              WRITE(NULERR,*) '              change in mass : ', &
!                            (zmass_post(jc)-zmass_pre(jc))/MAX(zmass_pre(jc),zmass_post(jc))*100._JPRB,"%"
!           ELSE
!              WRITE(NULERR,*) '              change in mass : ', &
!                            zmass_post(jc)-zmass_pre(jc)
!           ENDIF
!
!        ELSE IF( ABS(zmass_pre(jc)-zmass_post(jc)) > 0.001_JPRB*ABS(MAX(zmass_pre(jc),zmass_post(jc)))) THEN
!
!           WRITE(NULERR,*) 'm7_interface: m7 violates the mass conservation for compound number = ', jc, ">0.1%"
!
!           IF (MAX(zmass_pre(jc),zmass_post(jc)) >0._JPRB) THEN
!              WRITE(NULERR,*) '              change in mass : ', &
!                            (zmass_post(jc)-zmass_pre(jc))/MAX(zmass_pre(jc),zmass_post(jc))*100._JPRB,"%"
!           ELSE
!              WRITE(NULERR,*) '              change in mass : ', &
!                            zmass_post(jc)-zmass_pre(jc)
!           ENDIF
!
!        ENDIF
!
!     ENDDO
!
!     IF (ANY(loabort))THEN
!        WRITE(NULERR,*) 'Mass conservation failure for compounds:', loabort
!        CALL ABOR1 ('m7_interface : m7 violates the mass conservation')
!     ENDIF
!
!  ENDIF
!
!  !--- Auxiliary routines:
!
!  CONTAINS
!
!    SUBROUTINE sum_mass(pmasssum)
!
!      IMPLICIT NONE
!
!      REAL(KIND=JPRB),INTENT(INOUT) :: pmasssum(5)
!
!      pmasssum=0._JPRB
!
!      !--- Store stream in local array for optimization:
!
!      zgboxarea(kidia:kfdia)=gboxarea_2d(kidia:kfdia,krow)
!
!      DO jk=1,klev
!         DO jl=kidia,kfdia
!            pmasssum(1)=pmasssum(1) + (zgso2(jl,jk)         + &
!                                       zgso4(jl,jk)         + &
!                                       zaerml(jl,jk,iso4ns) + &
!                                       zaerml(jl,jk,iso4ks) + &
!                                       zaerml(jl,jk,iso4as) + &
!                                       zaerml(jl,jk,iso4cs))*zdpg(jl,jk)*zgboxarea(jl)
!
!            pmasssum(2)=pmasssum(2) + (zaerml(jl,jk,ibcks)  + &
!                                       zaerml(jl,jk,ibcas)  + &
!                                       zaerml(jl,jk,ibccs)  + &
!                                       zaerml(jl,jk,ibcki))*zdpg(jl,jk)*zgboxarea(jl)
!
!            pmasssum(3)=pmasssum(3) + (zaerml(jl,jk,iocks)  + &
!                                       zaerml(jl,jk,iocas)  + &
!                                       zaerml(jl,jk,ioccs)  + &
!                                       zaerml(jl,jk,iocki))*zdpg(jl,jk)*zgboxarea(jl)
!
!            pmasssum(4)=pmasssum(4) + (zaerml(jl,jk,issas)  + &
!                                       zaerml(jl,jk,isscs))*zdpg(jl,jk)*zgboxarea(jl)
!
!            pmasssum(5)=pmasssum(5) + (zaerml(jl,jk,iduas)  + &
!                                       zaerml(jl,jk,iducs)  + &
!                                       zaerml(jl,jk,iduai)  + &
!                                       zaerml(jl,jk,iduci))*zdpg(jl,jk)*zgboxarea(jl)
!         ENDDO
!      ENDDO
!
!    END SUBROUTINE sum_mass

!-------------------------------------------------------------------------------

!*      9.   COMPUTES VERTICALLY INTEGRATED QUANTITIES FOR MASS-MIXING RATIOS
!            ----------------------------------------------------------------

! NB: diagnostics equivalent to what was done in the original M7's "xt_burden"

ZTOTMSS(KIDIA:KFDIA,1:NM7AER)=0._JPRB
DO JAER=1, NM7AER
  IF (CTRAC(JAER) /= 'NUM') THEN
    DO JK=1,KLEV
      ZXTP1(KIDIA:KFDIA,JK,JAER) = ZXTM1(KIDIA:KFDIA,JK,JAER) + ZXTTE(KIDIA:KFDIA,JK,JAER)*PTSPHY
      ZTOTMSS(KIDIA:KFDIA,JAER)  = ZTOTMSS(KIDIA:KFDIA,JAER) + ZXTP1(KIDIA:KFDIA,JK,JAER)
    ENDDO
  ENDIF 
  PAERODDF(KIDIA:KFDIA,JAER,8) = ZTOTMSS(KIDIA:KFDIA,JAER)
ENDDO

ISTO1=30+1
ISTO2=30+ITRACM7
PAEROU8(KIDIA:KFDIA,ISTO1:ISTO2)=PAERODDF(KIDIA:KFDIA,1:ITRACM7,8)
    
!-------------------------------------------------------------------------------

!*     10.   COMPUTES OPTICAL THICKNESSES AND OPTICAL DEPTHS
!            -----------------------------------------------


! N.B.: This is done using the GEMS aerosol optical properties: 
!       This whole calculation should be revised and improved using
!       mode-relevant optical properties for internally mixed aerosols.

!-- define RH index from "clear-sky" (not yet!) relative humidity
DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    DO JTAB=1,12
      IF (ZRELHUM(JL,JK)*100._JPRB >= RRHTAB(JTAB)) THEN
        IRH(JL,JK)=JTAB
      ENDIF
    ENDDO
  ENDDO
ENDDO

IWAVL=8
ZOPDEPTH(KIDIA:KFDIA,1:8)=0._JPRB
DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    IRHH(JL) = IRH(JL,JK)
    IRRH = IRHH(JL)
!--
    ZALF_SU = ALF_SU(IRRH, IWAVL)
    ZALF_BC = ALF_BC(IWAVL)
    ZALF_OM = ALF_OM(IRRH, IWAVL)
    ZALF_SS = ALF_SS(IRRH, IWAVL, 1)
    ZALF_DD = ALF_DD( 1 ,IWAVL)
!--
    ZOPTHICK(JL,JK,1)= ZDPG(JL,JK) * &
      & (ZXTP1(JL,JK,ISO4NS) &
      & +ZXTP1(JL,JK,ISO4KS) &
      & +ZXTP1(JL,JK,ISO4AS) &
      & +ZXTP1(JL,JK,ISO4CS) ) * 1000._JPRB * ALF_SU(IRH(JL,JK),IWAVL)
    ZOPDEPTH(JL,1) = ZOPDEPTH(JL,1)+ZOPTHICK(JL,JK,1)
    ZOPTHICK(JL,JK,2)= ZDPG(JL,JK) *  &
      & (ZXTP1(JL,JK,IBCKS) &
      & +ZXTP1(JL,JK,IBCAS) &
      & +ZXTP1(JL,JK,IBCCS) ) * 1000._JPRB * ALF_BC(IWAVL)
    ZOPDEPTH(JL,2) = ZOPDEPTH(JL,2)+ZOPTHICK(JL,JK,2)
    ZOPTHICK(JL,JK,3)= ZDPG(JL,JK) *  &
      & (ZXTP1(JL,JK,IBCKI) ) * 1000._JPRB * ALF_BC(IWAVL)
    ZOPDEPTH(JL,3) = ZOPDEPTH(JL,3)+ZOPTHICK(JL,JK,3)
    ZOPTHICK(JL,JK,4)= ZDPG(JL,JK) *  &
      & (ZXTP1(JL,JK,IOCKS) &
      & +ZXTP1(JL,JK,IOCAS) &
      & +ZXTP1(JL,JK,IOCCS) ) * 1000._JPRB * ALF_OM(IRH(JL,JK),IWAVL)
    ZOPDEPTH(JL,4) = ZOPDEPTH(JL,4)+ZOPTHICK(JL,JK,4)
    ZOPTHICK(JL,JK,5)= ZDPG(JL,JK) *  &
      & (ZXTP1(JL,JK,IOCKI) ) * 1000._JPRB * ALF_OM( 1 , IWAVL)
    ZOPDEPTH(JL,5) = ZOPDEPTH(JL,5)+ZOPTHICK(JL,JK,5)
    ZOPTHICK(JL,JK,6)= ZDPG(JL,JK) *  &
      & (ZXTP1(JL,JK,ISSAS) * 1000._JPRB * ALF_SS(IRH(JL,JK),IWAVL, 1) &
      & +ZXTP1(JL,JK,ISSCS) * 1000._JPRB * ALF_SS(IRH(JL,JK),IWAVL, 3))
    ZOPDEPTH(JL,6) = ZOPDEPTH(JL,6)+ZOPTHICK(JL,JK,6)
    ZOPTHICK(JL,JK,7)= ZDPG(JL,JK) *  &
      & (ZXTP1(JL,JK,IDUAS) * 1000._JPRB * ALF_DD( 1 ,IWAVL) &
      & +ZXTP1(JL,JK,IDUCS) * 1000._JPRB * ALF_DD( 3 ,IWAVL))
    ZOPDEPTH(JL,7) = ZOPDEPTH(JL,7)+ZOPTHICK(JL,JK,7)
    ZOPTHICK(JL,JK,8)= ZDPG(JL,JK) *  &
      & (ZXTP1(JL,JK,IDUAI) * 1000._JPRB * ALF_DD( 1 ,IWAVL) &
      & +ZXTP1(JL,JK,IDUCI) * 1000._JPRB * ALF_DD( 3 ,IWAVL))
    ZOPDEPTH(JL,8) = ZOPDEPTH(JL,8)+ZOPTHICK(JL,JK,8)
  ENDDO
ENDDO

ISTO1=1
ISTO2=8
PAEROU8(KIDIA:KFDIA,ISTO1:ISTO2)=ZOPDEPTH(KIDIA:KFDIA,1:8)



!--------------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('M7_INTERFACE',1,ZHOOK_HANDLE)
END SUBROUTINE M7_INTERFACE
