subroutine vec2gp (cdconf,knumb,kstglo,&
 & pu ,pv ,pt ,pq ,pdiv, pvor ,po3 ,pgfl,psp,&
 & pu5,pv5,pt5,pq5,po35,pgfl5,psp5,&
 & porog,pgelat,pgelam,ppertts,YDGOM,YDGOM5, &
 & PTRAJ_SRFC,PTRAJ_CST)

!*** *VEC2GP*

!   Purpose.
!   --------
!      To transform a control vector to grid point space and accumulate
!      sums of squares of gridpoint values

!   Interface.
!   ----------

!      CALL VEC2GP

!   Explicit Arguments:
!                     cdconf   - 'A' => add squares of gridpoint values
!                                'B' => subtract squares of point values
!                     knumb    - number of values in buffer
!                     kstglo   - indexing for buffer: global start
!                     pu       - gridpoint values of zonal wind
!                     pv       - gridpoint values of meridional wind
!                     pt       - gridpoint values of temperature
!                     pq       - gridpoint values of relative humidity
!                     pdiv     - gridpoint values of divergence
!                     pvor     - gridpoint values of vorticity
!                     po3      - gridpoint values of ozone
!                     pgfl     - gridpoint values of GFL variables
!                     psp      - gridpoint values of LNSP
!                     porog    - gridpoint values of orography
!                     ppertts  - gridpoint values of Ts perturpations
!                     pgelat   - gridpoint values of latitude
!                     pgelam   - gridpoint values of longitude
!                     pxx5     - gridpoint trajectory values

!   Implicit Arguments:
!                     anebuf   - gridpoint buffer for analysis errors

!   Externals.
!   ----------

!   Reference.
!   ----------
!      RD Tech Memo 220.

!   Author.
!   -------
!    Mike Fisher *ECMWF*  Nov 95

!   Modifications.
!   --------------
!    M.Hamrud      01-Oct-2003 CY28 Cleaning
!    M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!    G. Desroziers 16-Mar-2006 No computation for surface variables if LECMWF=.F.
!    H.Varella : 2010-04-20 Divergence included
!    N. Bormann    08-Mar-2011 RTTOV-10 
!    J Hague       02-May-2012 Updated for new_gom 
!    A. Inness     24-Jan-2013 Add CHEM fields     
!    F. Vana  28-Nov-2013 : Redesigned trajectory handling

!-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMCT0   , ONLY : LECMWF
USE YOMVAR   , ONLY : NOANEF, LBGOBS  
USE YOMANEB  , ONLY : NANEBU, NANEBV, NANEBZ, NANEBR ,&
 & NANEBQ,   NANEBT,   NANEBDIV, NANEBVO, NANEBSP, ANEBUF   ,&
 & NANEBRAD, NANEBTCW, NANEBO3,  NANEBTO3, &
 & NANEBRH2, NANEBU10, NANEBV10, NANEBT2, NANERADS, &
 & NANERADL, NANEBGHG, NANEBGRG, NANEBAERO, NANEBCHEM
USE SURFACE_FIELDS_MIX , ONLY : YRSURF, GPOPER
USE YOEVDF   , ONLY : NVTYPES
USE GOM_MOD  , ONLY : TYPE_GOM
USE YOMJG    , ONLY : JB_STRUCT
USE YOMGRIB  , ONLY : NGRBO3, NGRBGHG, NGRBGRG, NGRBAERLG, NGRBAERSM
USE YOM_YGFL , ONLY : YGFL, JPGHG, JPGRG
USE YOMTRAJ  , ONLY : TRAJ_SRFC_TYPE, TRAJ_CST_TYPE, NGP5, NTRAJ_CST,&
 & LPRTTRAJ
USE YOMLUN   , ONLY : NULOUT

!-----------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PU(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PV(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQ(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIV(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVOR(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PO3(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL(YRDIM%NPROMA,YRDIMV%NFLEVG,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PU5(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PV5(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT5(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQ5(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PO35(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL5(YRDIM%NPROMA,YRDIMV%NFLEVG,YGFL%NDIM5) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP5(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROG(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGELAT(YRDIM%NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGELAM(YRDIM%NPROMA)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PPERTTS(YRDIM%NPROMA) 
TYPE(TYPE_GOM) ,INTENT(INOUT) ::  YDGOM
TYPE(TYPE_GOM) ,INTENT(INOUT) ::  YDGOM5
TYPE(TRAJ_SRFC_TYPE), INTENT(IN) :: PTRAJ_SRFC
TYPE(TRAJ_CST_TYPE) , INTENT(IN) :: PTRAJ_CST
!-----------------------------------------------------------------------

REAL(KIND=JPRB), DIMENSION(YRDIM%NPROMA,YRDIMV%NFLEVG)  ::ZUPP,ZVPP,ZTPP,ZRPP,ZQPP,ZZPP,ZO3PP
REAL(KIND=JPRB), DIMENSION(YRDIM%NPROMA,YRDIMV%NFLEVG,MAX(1,YGFL%NGHG))  ::ZGHGPP
REAL(KIND=JPRB), DIMENSION(YRDIM%NPROMA,YRDIMV%NFLEVG,MAX(1,YGFL%NGRG))  ::ZGRGPP
REAL(KIND=JPRB), DIMENSION(YRDIM%NPROMA,YRDIMV%NFLEVG,MAX(1,YGFL%NCHEM_ASSIM))  ::ZCHEMPP
REAL(KIND=JPRB), DIMENSION(YRDIM%NPROMA,YRDIMV%NFLEVG,MAX(1,JB_STRUCT%JB_DATA%NAEROCV)) ::ZAEROPP
REAL(KIND=JPRB), DIMENSION(YRDIM%NPROMA)         ::ZTCW,ZRH2M,ZU10M,ZV10M,ZT2M,ZTO3,ZCI,ZVEG
REAL(KIND=JPRB), DIMENSION(YRDIM%NPROMA,NANERADS) :: ZRADM
INTEGER(KIND=JPIM) :: ICH(NANERADS)
REAL(KIND=JPRB),TARGET  :: zane   (YRDIM%NPROMA,NOANEF)
REAL(KIND=JPRB),POINTER :: zaneu  (:,:)
REAL(KIND=JPRB),POINTER :: zanev  (:,:)
REAL(KIND=JPRB),POINTER :: zanez  (:,:)
REAL(KIND=JPRB),POINTER :: zaner  (:,:)
REAL(KIND=JPRB),POINTER :: zaneq  (:,:)
REAL(KIND=JPRB),POINTER :: zanet  (:,:)
REAL(KIND=JPRB),POINTER :: zanediv(:,:)
REAL(KIND=JPRB),POINTER :: zanevor(:,:)
REAL(KIND=JPRB),POINTER :: zaneo3 (:,:)
REAL(KIND=JPRB),POINTER :: zanerad(:,:)
REAL(KIND=JPRB),POINTER :: zanetcw(:)
REAL(KIND=JPRB),POINTER :: zaneto3(:)
REAL(KIND=JPRB),POINTER :: zanerh2(:)
REAL(KIND=JPRB),POINTER :: zaneu10(:)
REAL(KIND=JPRB),POINTER :: zanev10(:)
REAL(KIND=JPRB),POINTER :: zanet2 (:)
REAL(KIND=JPRB),POINTER :: zanesp (:)
REAL(KIND=JPRB) :: ZSP_SB5(YRDIM%NPROMA,YRSURF%YSP_SBD%NLEVS,YRSURF%YSP_SBD%NDIM)
REAL(KIND=JPRB) :: ZSP_SG5(YRDIM%NPROMA,YRSURF%YSP_SGD%NDIM)
REAL(KIND=JPRB) :: ZSP_RR5(YRDIM%NPROMA,YRSURF%YSP_RRD%NDIM)
REAL(KIND=JPRB) :: ZSD_VF5(YRDIM%NPROMA,YRSURF%YSD_VFD%NDIM)

TYPE TYPE_ZANEGEMS
  REAL(KIND=JPRB), POINTER :: ZANE(:,:) 
END TYPE TYPE_ZANEGEMS
TYPE(TYPE_ZANEGEMS) :: ylaneghg(YGFL%nghg)
TYPE(TYPE_ZANEGEMS) :: ylanegrg(YGFL%ngrg)
TYPE(TYPE_ZANEGEMS) :: ylanechem(YGFL%nchem_assim)
TYPE(TYPE_ZANEGEMS) :: ylaneaero(JB_STRUCT%JB_DATA%naerocv)

INTEGER(KIND=JPIM) :: ist,iend,istc,iendc,ILEN,ISOBT,INRCH &
 & ,jlev,jrof,jch
REAL(KIND=JPRB) :: zsign,ZRTFREEZSICE,ZRVCOV(0:NVTYPES)
REAL(KIND=JPRB) :: ZTEMP(YRDIM%NPROMA,NGP5), ZTEMPC(YRDIM%NPROMA,NTRAJ_CST)
LOGICAL :: LLO3JB
INTEGER(KIND=JPIM) :: JGHG, IGHG, JGRG, IGRG, IAERO, JCHEM, ICHEM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "surf_inq.h"
#include "abor1.intfb.h"
#include "bgobs.intfb.h"
#include "sc2rdg.intfb.h"
#include "sc2wrg.intfb.h"
#include "sigam.intfb.h"

!-----------------------------------------------------------------------
ASSOCIATE(NFLEVG=>YRDIMV%NFLEVG, &
 & NPROMA=>YRDIM%NPROMA, &
 & YGHG=>YGFL%YGHG, NCHEM=>YGFL%NCHEM, NGHG=>YGFL%NGHG, &
 & NAERO=>YGFL%NAERO, YCHEM=>YGFL%YCHEM, &
 & NCHEM_ASSIM=>YGFL%NCHEM_ASSIM, NGRG=>YGFL%NGRG, &
 & YSP_SG=>YRSURF%YSP_SG, YSP_SB=>YRSURF%YSP_SB, YSP_RRD=>YRSURF%YSP_RRD, &
 & YSP_SGD=>YRSURF%YSP_SGD, YSP_RR=>YRSURF%YSP_RR, YSP_SBD=>YRSURF%YSP_SBD, &
 & YSD_VF=>YRSURF%YSD_VF, YSD_VFD=>YRSURF%YSD_VFD)
IF (LHOOK) CALL DR_HOOK('VEC2GP',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------

LLO3JB=ANY(JB_STRUCT%SPJB_VARS_INFO(:)%IGRIBCODE==NGRBO3)

CALL SURF_INQ(PRTFREEZSICE=ZRTFREEZSICE,PRVCOV=ZRVCOV)

zaneu  => zane(:,NANEBU +1 : NANEBU +NFLEVG)
zanev  => zane(:,NANEBV +1 : NANEBV +NFLEVG)
zanez  => zane(:,NANEBZ +1 : NANEBZ +NFLEVG)
zaneq  => zane(:,NANEBQ +1 : NANEBQ +NFLEVG)
zanet  => zane(:,NANEBT +1 : NANEBT +NFLEVG)
zanediv=> zane(:,NANEBDIV+1 : NANEBDIV+NFLEVG)
zanevor=> zane(:,NANEBVO+1 : NANEBVO+NFLEVG)
zanesp => zane(:,NANEBSP+1)
IF(LBGOBS) THEN
  zanerad=> zane(:,NANEBRAD+1: NANEBRAD+NANERADS)
  zaner  => zane(:,NANEBR +1 : NANEBR +NFLEVG)
  zanetcw=> zane(:,NANEBTCW+1)
  zanerh2=> zane(:,NANEBRH2+1)
  zaneu10=> zane(:,NANEBU10+1)
  zanev10=> zane(:,NANEBV10+1)
  zanet2 => zane(:,NANEBT2 +1)
ENDIF
IF(LLO3JB) zaneo3 => zane(:,NANEBO3+1 : NANEBO3+NFLEVG)
IF(LLO3JB.AND. LBGOBS)  zaneto3=> zane(:,NANEBTO3+1)
IF(NGHG > 0) THEN
  IGHG=0
  DO JGHG=1,JPGHG
    IF(ANY(JB_STRUCT%SPJB_VARS_INFO(:)%IGRIBCODE==NGRBGHG(JGHG))) THEN
      IGHG=IGHG+1
      ylaneghg(IGHG)%zane => zane(:,NANEBGHG(IGHG)+1 : NANEBGHG(IGHG)+NFLEVG)
    ENDIF
  ENDDO
ENDIF
IF(NGRG > 0) THEN
  IGRG=0
  DO JGRG=1,JPGRG
    IF(ANY(JB_STRUCT%SPJB_VARS_INFO(:)%IGRIBCODE==NGRBGRG(JGRG))) THEN
      IGRG=IGRG+1
      ylanegrg(IGRG)%zane => zane(:,NANEBGRG(IGRG)+1 : NANEBGRG(IGRG)+NFLEVG)
    ENDIF
  ENDDO
ENDIF

IF(NCHEM_ASSIM > 0) THEN
  ICHEM=0
  DO JCHEM=1,NCHEM
    IF(ANY(JB_STRUCT%SPJB_VARS_INFO(:)%IGRIBCODE==YCHEM(JCHEM)%IGRBCODE .AND. YCHEM(JCHEM)%LASSIM)) THEN
      ICHEM=ICHEM+1
      ylanechem(ICHEM)%zane => zane(:,NANEBCHEM(ICHEM)+1 : NANEBCHEM(ICHEM)+NFLEVG)
    ENDIF
  ENDDO
  IF(ICHEM /= NCHEM_ASSIM) THEN
    CALL ABOR1 ('VEC2GP: Wrong number of CHEM fields, ICHEM/=NCHEM_ASSIM')
  ENDIF
ENDIF

IF(JB_STRUCT%JB_DATA%NAEROCV > 0) THEN
 IAERO=0
 IF(JB_STRUCT%JB_DATA%NAEROCV == 2) THEN  
    IF(ANY(JB_STRUCT%SPJB_VARS_INFO(:)%IGRIBCODE== NGRBAERLG )) THEN
      IAERO=IAERO+1
      ylaneaero(IAERO)%zane => zane(:,NANEBAERO(IAERO)+1 : NANEBAERO(IAERO)+NFLEVG)
    ENDIF
    IF(ANY(JB_STRUCT%SPJB_VARS_INFO(:)%IGRIBCODE== NGRBAERSM )) THEN
      IAERO=IAERO+1
      ylaneaero(IAERO)%zane => zane(:,NANEBAERO(IAERO)+1 : NANEBAERO(IAERO)+NFLEVG)
    ENDIF
 ELSE
    IF(ANY(JB_STRUCT%SPJB_VARS_INFO(:)%IGRIBCODE== NGRBAERLG )) THEN
      IAERO=IAERO+1
      ylaneaero(IAERO)%zane => zane(:,NANEBAERO(IAERO)+1 : NANEBAERO(IAERO)+NFLEVG)
    ENDIF
 ENDIF ! BEN - DUAL CV
ENDIF

!--- decide whether to add or subtract squares

if (cdconf == 'A') then
  zsign =  1.0_JPRB
else
  zsign = -1.0_JPRB
endif

!--- read analysis error buffer

ist   = 1
iend  = knumb
istc  = 1
iendc = knumb

call SC2RDG (ANEBUF,kstglo,istc,iendc,zane)

!--- read surface fields

! Have to set these to zero as GPOPER does not know about ist:iend
ZTEMP(:,:) =0.0_JPRB
ZTEMPC(:,:)=0.0_JPRB
ZTEMP(IST:IEND,:)=PTRAJ_SRFC%MIX_SRFC(IST:IEND,:)
ZTEMPC(IST:IEND,:)=PTRAJ_CST%MIX_CST (IST:IEND,:)
CALL GPOPER('GETTRAJ',YRSURF,PSP_SB=ZSP_SB5,PSP_SG=ZSP_SG5,PSP_RR=ZSP_RR5,PSD_VF=ZSD_VF5,&
 & PFIELD=ZTEMP,PFIELD2=ZTEMPC)
IF (LPRTTRAJ.AND.PTRAJ_SRFC%LASTCHUNK) WRITE(NULOUT,*)'GREPTRAJ READ TRAJ_CST and TRAJ_SRFC in VEC2GP'

!--- calculate observed quantites, at g.p.
!--- prepare request of a number of tovs channels and channel numbers

ILEN=1+iend-ist
IF(LBGOBS) THEN
  ISOBT=1
  INRCH =NANERADS
  ICH(:)=NANERADL(:)
  DO JROF=IST,IEND
    IF (LECMWF) THEN
      ZCI(JROF)=ZSD_VF5(1,YSD_VF%YCI%MP)
      ZVEG(JROF)=&
       & ZSD_VF5(JROF,YSD_VF%YCVH%MP)*ZRVCOV(NINT(ZSD_VF5(JROF,YSD_VF%YTVH%MP)))+&
       & ZSD_VF5(JROF,YSD_VF%YCVL%MP)*ZRVCOV(NINT(ZSD_VF5(JROF,YSD_VF%YTVL%MP)))  
    ELSE
      ZVEG(JROF)=ZSD_VF5(1,YSD_VF%YVEG%MP)
      IF (ZSP_RR5(JROF,YSP_RR%YT%MP) < ZRTFREEZSICE) THEN
        ZCI(JROF)=1.
      ELSE
        ZCI(JROF)=0.
      ENDIF
    ENDIF
  ENDDO
  ZRADM(:,:)=0.0_JPRB              ! BGOBS might not perform Radiance calc.
  call BGOBS(cdconf,ILEN,ICH,INRCH,POROG,PGELAT,PGELAM,&
   & ZSD_VF5(ist,YSD_VF%YLSM%MP),ZSP_RR5(ist,YSP_RR%YT%MP),ZSP_SB5(ist,1,YSP_SB%YQ%MP),&
   & ZSP_SG5(1,YSP_SG%YF%MP),ZSD_VF5(ist,YSD_VF%YZ0F%MP),ZVEG ,ZCI,&
   & PU(ist,1),PV(ist,1),PT(ist,1),&
   & PQ(ist,1) ,PO3(ist,1),PGFL(ist,1,1),PSP(ist),PPERTTS(ist),&
   & PU5(ist,1),PV5(ist,1),PT5(ist,1),&
   & PQ5(ist,1),PO35(ist,1),PGFL5(ist,1,1),PSP5(ist),&
   & ZUPP(ist,1),ZVPP(ist,1),ZTPP(ist,1),&
   & ZRPP(ist,1),ZQPP(ist,1),ZO3PP(ist,1),ZGHGPP(ist,1,1),ZGRGPP(ist,1,1),ZAEROPP(ist,1,1),&
   & ZCHEMPP(ist,1,1),ZRADM(ist,1),ZZPP(ist,1),ZTCW(ist),ZTO3(ist),&
   & ZRH2M(ist),ZU10M(ist),ZV10M(ist),ZT2M(ist),YDGOM,YDGOM5)
ELSE
!--- calculate linearized geopotential
  call SIGAM(NPROMA,1,ZZPP(ist,1),pt(ist,1),psp(ist),ILEN,NFLEVG)
  do jlev=1,NFLEVG
    do jrof=ist,iend
      ZUPP(jrof,jlev)=pu(jrof,jlev)
      ZVPP(jrof,jlev)=pv(jrof,jlev)
      ZTPP(jrof,jlev)=pt(jrof,jlev)
      ZQPP(jrof,jlev)=pq(jrof,jlev)
      IF(LLO3JB) ZO3PP(jrof,jlev)=po3(jrof,jlev)
      DO IGHG=1,NGHG
        ZGHGPP(jrof,jlev,IGHG)=0.0 !stj  NEEDS PROPER VALUES
      ENDDO
      DO IAERO=1,JB_STRUCT%JB_DATA%NAEROCV
        ZAEROPP(jrof,jlev,IAERO)=0.0 !stj  NEEDS PROPER VALUES
      ENDDO
      DO IGRG=1,NGRG
        ZGRGPP(jrof,jlev,IGRG)=0.0 !std  NEEDS PROPER VALUES
      ENDDO
      DO ICHEM=1,NCHEM_ASSIM
        ZCHEMPP(jrof,jlev,ICHEM)=0.0 !std  NEEDS PROPER VALUES
      ENDDO
    enddo
  enddo
ENDIF

!--- accumulate model upper air variances

do jlev=1,NFLEVG
!OCL NOALIAS
  do jrof=ist,iend
    zaneu  (jrof,jlev) = zaneu(jrof,jlev)+zsign*ZUPP(jrof,jlev)**2
    zanev  (jrof,jlev) = zanev(jrof,jlev)+zsign*ZVPP(jrof,jlev)**2
    zanet  (jrof,jlev) = zanet(jrof,jlev)+zsign*ZTPP(jrof,jlev)**2
    zanez  (jrof,jlev) = zanez(jrof,jlev)+zsign*ZZPP(jrof,jlev)**2
    IF(LBGOBS) zaner  (jrof,jlev) = zaner(jrof,jlev)+zsign*ZRPP(jrof,jlev)**2
    zaneq  (jrof,jlev) = zaneq(jrof,jlev)+zsign*ZQPP(jrof,jlev)**2
    zanediv(jrof,jlev) = zanediv(jrof,jlev)+zsign*pdiv(jrof,jlev)**2
    zanevor(jrof,jlev) = zanevor(jrof,jlev)+zsign*pvor(jrof,jlev)**2
    IF(LECMWF.AND.LLO3JB) zaneo3(jrof,jlev) = zaneo3(jrof,jlev)+zsign*ZO3PP(jrof,jlev)**2
    DO IGHG=1,NGHG
      ylaneghg(ighg)%zane(jrof,jlev) = ylaneghg(ighg)%zane(jrof,jlev)+zsign*ZGHGPP(jrof,jlev,IGHG)**2
    ENDDO
    DO IGRG=1,NGRG
      ylanegrg(igrg)%zane(jrof,jlev) = ylanegrg(igrg)%zane(jrof,jlev)+zsign*ZGRGPP(jrof,jlev,IGRG)**2
    ENDDO
    DO ICHEM=1,NCHEM_ASSIM
      ylanechem(ichem)%zane(jrof,jlev) = ylanechem(ichem)%zane(jrof,jlev)+zsign*ZCHEMPP(jrof,jlev,ICHEM)**2
    ENDDO
    DO IAERO=1,JB_STRUCT%JB_DATA%NAEROCV
      ylaneaero(iaero)%zane(jrof,jlev) = ylaneaero(iaero)%zane(jrof,jlev)+zsign*ZAEROPP(jrof,jlev,IAERO)**2
    ENDDO
  enddo
enddo

!--- accumulate tovs radiance variances

IF(LBGOBS) THEN
  do jch=1,NANERADS
!OCL NOALIAS
    do jrof=ist,iend
      zanerad(jrof,jch) = zanerad(jrof,jch)+zsign*ZRADM(jrof,jch)**2
    enddo
  enddo
ENDIF

!--- accumulate model surface variances

!OCL NOALIAS
do jrof=ist,iend
  zanesp(jrof)  = zanesp(jrof)  + zsign*psp(jrof)**2
  IF(LBGOBS.AND.LECMWF) THEN
    zanetcw(jrof) = zanetcw(jrof) + zsign*ZTCW(jrof)**2
    zanerh2(jrof) = zanerh2(jrof) + zsign*ZRH2M(jrof)**2
    zaneu10(jrof) = zaneu10(jrof) + zsign*ZU10M(jrof)**2
    zanev10(jrof) = zanev10(jrof) + zsign*ZV10M(jrof)**2
    zanet2 (jrof) = zanet2 (jrof) + zsign*ZT2M(jrof)**2
    IF(LLO3JB) zaneto3(jrof) = zaneto3(jrof) + zsign*ZTO3(jrof)**2
  ENDIF
enddo

!--- write buffer

call SC2WRG (ANEBUF,kstglo,istc,iendc,zane)

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('VEC2GP',1,ZHOOK_HANDLE)
END ASSOCIATE
end subroutine vec2gp
