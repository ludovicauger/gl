SUBROUTINE SUEJBSTD(YDGEOMETRY,YDFIELDS,YDMTRAJ,CDJBTYPE,KPRT,PCOVTPS,PCOVP,PCOVD,PCOVQ,KLEV,KNUMB)

!**** *SUEJBSTD* - Prepare gdpt standard errors for background constraint Jb

!     Purpose. Prepare the error covariance model.
!     --------

!     Interface. CALL SUEJBSTD
!     ----------

!     Explicit arguments : In : CDJBTYPE = config string for Jb
!     -------------------- In : KPRT = print level
!                          In : PCOVx   = covariances for parameter x
!                               (only used by CDJBTYPE=NONSEP93)

!     Implicit arguments : common YOMJG and related files.
!     --------------------

!     Method.
!     -------
!         Compute total variance vertical profiles (sometimes using
!          an f-plane balance assumption).
!         Empirically reduce NMC-method variances to agree with 6-h
!          forecast std devs.
!         Compute length-scales as a parameter in the correlation model:
!          f(r)=A.exp(-r^2/(2a^2)) --> a=\sqrt{ \frac{-2 f(0)}{f''(0)} }
!          There is a 2 because we are in 2-D.

!     Externals: see below.
!     ----------

!     Author : Andras Horanyi *CNRM/GMAP/EXT*  (based on SUJBSTD of ARPEGE)
!     --------
!      97-11-20 ORIGINAL

!     Modifications :
!     ---------------
!      01-03-15 : C. Fischer: FCEMN is now a f90 structure. SUECGES is now
!                           called directly from SU0YOMB.
!      R. El Khatib : 01-08-07 Pruning options
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      C.Soci        07-Oct-2004 CY29 cleaning
!      T. Montmerle: May 2011      oopsimization
!      B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!                               and renamed function
!                               O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!                               O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK 

USE YOMCT0   , ONLY : NCONF    ,LBACKG
USE YOMMP0   , ONLY : NPROC
USE YOMJG    , ONLY : JB_STRUCT ! REDNMC,FCEMN3D,FCEMN2D,FCEMN
                                ! SPJB_VARS_INFO, N_SPJB_VARS
USE YOMGRIB  , ONLY : NGRBVO, NGRBD, NGRBT, NGRBQ,  NGRBLNSP
USE YEMLAP   , ONLY : YRLEP
USE YOMVERT  , ONLY : YRVAB
USE YOMLUN   , ONLY : NULOUT
USE MPL_MODULE

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
TYPE(FIELDS), INTENT(INOUT)      :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)       :: YDMTRAJ
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUMB 
CHARACTER(LEN=10) ,INTENT(IN)    :: CDJBTYPE 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPRT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOVTPS(KLEV+1,KLEV+1,0:KNUMB-1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOVP(KLEV,KLEV,0:KNUMB-1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOVD(KLEV,KLEV,0:KNUMB-1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOVQ(KLEV,KLEV,0:KNUMB-1) 
!     ------------------------------------------------------------------
REAL(KIND=JPRB) :: ZVARP(YDGEOMETRY%YRDIMV%NFLEVG),ZVARD(YDGEOMETRY%YRDIMV%NFLEVG),ZVARQ(YDGEOMETRY%YRDIMV%NFLEVG),&
 & ZVART(YDGEOMETRY%YRDIMV%NFLEVG),ZVARTU(YDGEOMETRY%YRDIMV%NFLEVG),ZVARSP,ZVARSPU  
REAL(KIND=JPRB) :: ZVARVO(YDGEOMETRY%YRDIMV%NFLEVG),ZVARU(YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZFCEMN_VO, ZFCEMN_D, ZFCEMN_TU,  ZFCEMN_Q
INTEGER(KIND=JPIM) ::  J1, JJ, JN, IPTJBVO, IPTJBD,&
                    & IPTJBTU, IPTJBQ, IPTJBPSU, JFIELD

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "suecges.intfb.h"

#include "fkstar.func.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEJBSTD',0,ZHOOK_HANDLE)

ASSOCIATE(NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG, &
 & NSMAX=>YDGEOMETRY%YRDIM%NSMAX)
!     ------------------------------------------------------------------

!        0. Preliminary checks

WRITE(NULOUT,*) 'SUEJBSTD: Jb std errors, config=',CDJBTYPE
IF (CDJBTYPE=='STABAL96') THEN
  IF((KLEV /= NFLEVG).OR.(KNUMB-1 /= NSMAX))&
   & CALL ABOR1('BAD INTERFACE TO SUEJBSTD')  
ELSE
  CALL ABOR1('SUEJBSTD: Unknown Jb std errors config')
ENDIF
!-----------------------------------------------------------------------

!        1. Standard errors, STABAL96-style (John Derber's balance)

WRITE(NULOUT,*) '1.Setup vertical profiles from covariances'
WRITE(NULOUT,*) '  using f-plane balance with vorticity'

!         1.1 Total variances

!        Note that total T,ps,P and D are NOT Jb variables.
!        However, total D can be safely identified to with  D.
!        Total mass is estimated from streamfunction with f-plane approximation.

!ms
!  we do not need to sum up through INUMKSTAR because in statfiles we have
!  covariances for whole subellipse
!ms

DO J1=1,NFLEVG
  ZVARVO(J1)=0.0_JPRB
  ZVARD (J1)=0.0_JPRB
  ZVARTU(J1)=0.0_JPRB
  ZVARQ (J1)=0.0_JPRB
  ZVARU (J1)=0.0_JPRB
  ZVARP (J1)=0.0_JPRB
  DO JN=0,NSMAX
!!            ZVARVO(J1)= ZVARVO(J1)+(INUMKSTAR(JN)*PCOVP(J1,J1,JN))
    ZVARVO(J1)= ZVARVO(J1)+PCOVP(J1,J1,JN)
!!            ZVARD(J1) = ZVARD (J1)+(INUMKSTAR(JN)*PCOVD(J1,J1,JN))
    ZVARD(J1) = ZVARD (J1)+PCOVD(J1,J1,JN)
!!            ZVARTU(J1)= ZVARTU(J1)+(INUMKSTAR(JN)*PCOVTPS(J1,J1,JN))
    ZVARTU(J1)= ZVARTU(J1)+PCOVTPS(J1,J1,JN)
!!            ZVARQ(J1) = ZVARQ (J1)+(INUMKSTAR(JN)*PCOVQ(J1,J1,JN))
    ZVARQ(J1) = ZVARQ (J1)+PCOVQ(J1,J1,JN)
!!            ZVARU(J1) = ZVARU (J1)+(-0.5*YRLEP%RLEPINN(YRLEP%NPNE(JN))*
!!     &                   INUMKSTAR(JN)*PCOVP(J1,J1,JN))
    ZVARU(J1) = ZVARU (J1)+(-0.5_JPRB*YRLEP%RLEPINN(YRLEP%NPNE(JN))*PCOVP(J1,J1,JN))
!!            ZVARP(J1) = ZVARP (J1)+(YRLEP%RLEPINN(YRLEP%NPNE(JN))**2)*
!!     &                   INUMKSTAR(JN)*PCOVP(J1,J1,JN)
    ZVARP(J1) = ZVARP (J1)+(YRLEP%RLEPINN(YRLEP%NPNE(JN))**2)*PCOVP(J1,J1,JN)
!           Here ZVARP is streamfunction, not mass !
  ENDDO
ENDDO
!!        ZVARSPU=SUM(INUMKSTAR(:)*PCOVTPS(NFLEVG+1,NFLEVG+1,:))
ZVARSPU=SUM(PCOVTPS(NFLEVG+1,NFLEVG+1,:))

WRITE(NULOUT,*) ' WARNING - Total Tps profiles ',&
 & ' are not implemented yet - approx by scaled unbal profile'  
ZVART(:)=ZVARTU(:)*4._JPRB
ZVARSP=ZVARSPU*4._JPRB

!         2.2 Length-scale = sqrt(-2 f(0)/f''(0) )
!             Streamfunction is the inverse laplacian of vorticity
!             and its length scale is close to that of mass

! I had some strange Pb/abort here... and this is just diagnostics...

!ms        DO JJ=1,NFLEVG
!ms          ZLENP(JJ)=0.
!ms          DO JN=0,NSMAX
!ms!!            ZLENP(JJ)=ZLENP(JJ)+( -RLEPINN(NPME(1)+JN)*INUMKSTAR(JN)*
!ms            ZLENP(JJ)=ZLENP(JJ)+( -RLEPINN(NPME(1)+JN)*
!ms     &          PCOVP(JJ,JJ,JN) )/ZVARP(JJ)
!ms            ZLENP(JJ)=SQRT(2./ZLENP(JJ))
!ms          ENDDO
!ms        ENDDO
!ms        IF (KPRT>=1) THEN
!ms          WRITE(NULOUT,*) ' Balanced Mass Length-Scale: '
!ms          WRITE(NULOUT,'(7(1X,F10.1))') (ZLENP(JJ),JJ=1,NFLEVG)
!ms        ENDIF

!         2.3 Load vertical profile arrays:
!             REDNMC is an empirical reduction to get the NMC-method
!             variances to agree with typical 6-hour forecast errors.
!             The f-plane approximation is ok for z except near the ground.


IPTJBVO  = HUGE(IPTJBVO)
IPTJBD   = HUGE(IPTJBD)
IPTJBTU  = HUGE(IPTJBTU)
IPTJBQ   = HUGE(IPTJBQ)
IPTJBPSU = HUGE(IPTJBPSU)
DO JFIELD=1,JB_STRUCT%CONFIG%N_SPJB_VARS
  IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBVO) THEN
    IPTJBVO = JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
  ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBD) THEN
    IPTJBD  = JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
  ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBT) THEN
    IPTJBTU = JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
  ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBQ) THEN
    IPTJBQ  = JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
  ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBLNSP) THEN
    IPTJBPSU= JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
  ELSE
    WRITE (NULOUT,*) 'DON''T KNOW WHAT TO DO WITH GRIB CODE ',&
                    & JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE
  ENDIF
ENDDO


DO JJ=1,NFLEVG

  IF (IPTJBVO/=HUGE(IPTJBVO)) THEN
    JB_STRUCT%JB_DATA%FCEMN3D(JJ,IPTJBVO )=&
                    & JB_STRUCT%CONFIG%REDNMC*SQRT(ZVARVO(JJ))
  ENDIF
  IF (IPTJBD/=HUGE(IPTJBD)) THEN
    JB_STRUCT%JB_DATA%FCEMN3D(JJ,IPTJBD  )=&
                    & JB_STRUCT%CONFIG%REDNMC*SQRT(ZVARD(JJ))
  ENDIF
  JB_STRUCT%FCEMN%U(JJ) =JB_STRUCT%CONFIG%REDNMC*SQRT(ZVARU(JJ))
  JB_STRUCT%FCEMN%Z(JJ) =JB_STRUCT%CONFIG%REDNMC*SQRT(ZVARP(JJ))
  JB_STRUCT%FCEMN%T(JJ) =JB_STRUCT%CONFIG%REDNMC*SQRT(ZVART(JJ))
  IF (IPTJBTU/=HUGE(IPTJBTU)) THEN
    JB_STRUCT%JB_DATA%FCEMN3D(JJ,IPTJBTU )=&
                     & JB_STRUCT%CONFIG%REDNMC*SQRT(ZVARTU(JJ))
  ENDIF
  ! for ALADIN, Q should be always rescaled - not phased with CY22T1_r2 
  IF (IPTJBQ/=HUGE(IPTJBQ)) THEN
    JB_STRUCT%JB_DATA%FCEMN3D(JJ,IPTJBQ  )=&
                     & JB_STRUCT%CONFIG%REDNMC*SQRT(ZVARQ(JJ))
  ENDIF
ENDDO
 
IF (IPTJBPSU/=HUGE(IPTJBPSU)) THEN
  JB_STRUCT%JB_DATA%FCEMN2D(IPTJBPSU)= JB_STRUCT%CONFIG%REDNMC*SQRT(ZVARSPU)
ENDIF

JB_STRUCT%FCEMN%PS = JB_STRUCT%CONFIG%REDNMC*SQRT(ZVARSP)

IF(KPRT>=1)THEN

  WRITE(NULOUT,*) 'Jb preliminary vertical stdev profiles:'
  WRITE(NULOUT,*) '(-999.0 indicates variable is not in Jb)'
  IF (IPTJBPSU/=HUGE(IPTJBPSU)) THEN
    WRITE(NULOUT,*) ' unbal ps : ',JB_STRUCT%JB_DATA%FCEMN2D(IPTJBPSU)*YRVAB%VP00
  ELSE
    WRITE(NULOUT,*) ' unbal ps : ',-999.0_JPRB
  ENDIF
  WRITE(NULOUT,*) ' total ps : ',JB_STRUCT%FCEMN%PS *YRVAB%VP00
  WRITE(NULOUT,*) '       Vor      unbal Div  '//&
   & '    Wind        mass    '//&
   & '     T       unbal T    '//&
   & '     Q'  
 
  DO JJ=1,NFLEVG
    IF (IPTJBVO/=HUGE(IPTJBVO)) THEN
      ZFCEMN_VO = JB_STRUCT%JB_DATA%FCEMN3D(JJ,IPTJBVO)
    ELSE
      ZFCEMN_VO = -999.0_JPRB
    ENDIF
    IF (IPTJBD/=HUGE(IPTJBD)) THEN
      ZFCEMN_D = JB_STRUCT%JB_DATA%FCEMN3D(JJ,IPTJBD)
    ELSE
      ZFCEMN_D = -999.0_JPRB
    ENDIF
    IF (IPTJBTU/=HUGE(IPTJBTU)) THEN
      ZFCEMN_TU = JB_STRUCT%JB_DATA%FCEMN3D(JJ,IPTJBTU)
    ELSE
      ZFCEMN_TU = -999.0_JPRB
    ENDIF
    IF (IPTJBQ/=HUGE(IPTJBQ)) THEN
      ZFCEMN_Q = JB_STRUCT%JB_DATA%FCEMN3D(JJ,IPTJBQ)
    ELSE
      ZFCEMN_Q = -999.0_JPRB
    ENDIF

    WRITE(NULOUT,'(I3,7(1X,G11.4))') JJ,ZFCEMN_VO,&
     & ZFCEMN_D,JB_STRUCT%FCEMN%U(JJ) ,JB_STRUCT%FCEMN%Z(JJ),&
     & JB_STRUCT%FCEMN%T(JJ),ZFCEMN_TU,ZFCEMN_Q
  ENDDO
ENDIF

!-----------------------------------------------------------------------

!        9. Initialize gridpoint sigma-b's from external file

WRITE(NULOUT,*) '2.Read sigma-b fields from GRIB gdpt file'
CALL FLUSH(NULOUT)
IF (NPROC>1) THEN
  CALL GSTATS(721,0)
  CALL MPL_BARRIER(CDSTRING='SUEJBSTD:')
  CALL GSTATS(721,1)
ENDIF
IF(NCONF==801.AND. .NOT.LBACKG) CALL SUECGES(YDGEOMETRY,YDFIELDS,YDMTRAJ)

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUEJBSTD',1,ZHOOK_HANDLE)
END SUBROUTINE SUEJBSTD
