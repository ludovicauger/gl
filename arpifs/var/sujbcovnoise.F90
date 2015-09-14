SUBROUTINE SUJBCOVNOISE(YDGEOMETRY,PCOVTPS,PCOVP,PCOVD,PCOVQ,KLEV,KNUMB)  
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
 
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY  : JPIM, JPRB
USE YOMHOOK  , ONLY  : LHOOK, DR_HOOK
USE YOMJG    , ONLY  : JB_STRUCT
USE YOMLEG   , ONLY  : YRCSGLEG
USE YOMLUN   , ONLY  : NULOUT
USE YOMMP0   , ONLY  : NPRTRW, NPRCIDS, MYPROC, MYSETW, MYSETV  
USE YOMTAG   , ONLY  : MTAGFCE
USE MPL_MODULE
 
!**** *SUJBCOVNOISE* - 

!     Purpose. Calculate sampling noise energy.
!     --------

!     ----------
!     Interface. CALL SUJBCOVNOISE(...)
!     ----------

!     Explicit arguments : In/out : PCOVx    = covariances for parameter x
!     -------------------- In     : KLEV     = number of levels in PCOVx
!                          In     : KNUMB    = number of spectral matrices in PCOVx
 
!     Method.
!     -------
        
!     Reference. Courtier & al part I 1997
!     ---------  

!     Author : Laure Raynaud
!     --------
!      Original   09-
 
!     Modifications :
!     ---------------
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUMB
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOVTPS(KLEV+1,KLEV+1,0:KNUMB-1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOVP(KLEV,KLEV,0:KNUMB-1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOVD(KLEV,KLEV,0:KNUMB-1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOVQ(KLEV,KLEV,0:KNUMB-1) 

INTEGER(KIND=JPIM), EXTERNAL :: MYSENDSET
REAL(KIND=JPRB) :: ZPNM0(YDGEOMETRY%YRDIM%NDGNH,2*YDGEOMETRY%YRDIM%NSMAX), &
 & ZPNM0_TP(2*YDGEOMETRY%YRDIM%NSMAX,YDGEOMETRY%YRDIM%NDGNH)
REAL(KIND=JPRB), ALLOCATABLE :: ZCOVSP(:,:),ZCOVGP(:,:),ZCOVGPSQ(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZPSE(:,:) 
 
INTEGER(KIND=JPIM) :: IOF, IOMASTER, JFIL, JGL, JN, JLEV, IVARMAX, IDIM 
INTEGER(KIND=JPIM) :: JROC,ISENDSETA,IBFLEN,IMSGLEN,IRECV,ISEND,ITAG
REAL(KIND=JPRB) :: ZASY, ZSYM

REAL(KIND=JPRB) :: ZHOOK_HANDLE

 CHARACTER(LEN=15) :: CLNAME

!     ------------------------------------------------------------------

#include "trans_inq.h"

#include "abor1.intfb.h"
#include "set2pe.intfb.h"

!     ------------------------------------------------------------------
 
IF (LHOOK) CALL DR_HOOK('SUJBCOVNOISE',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NDGLG=>YDDIM%NDGLG, NDGNH=>YDDIM%NDGNH, NRESOL=>YDDIM%NRESOL, &
 & NSMAX=>YDDIM%NSMAX, &
 & NPROCM=>YDMP%NPROCM)
 
!     -----------------------------------------------------------------
!     Note the links with the notations of Courtier et al 97, part I :
!         zspec is the power spectrum = (2n+1)bn
!         bn = zspec/(2n+1) is the modal spectrum
!         fn = sqrt(2n+1)bn = zspec/sqrt(2n+1) is the representation
!                      with speree(fn)=gridpoint structure
!         fgscnm=sqrt( (2n+1)/zspec ) is the inverse square root
!         hn = sqrt(sqrt(2n+1)fn) = sqrt(zspec) is the repr of the convol sqrt
!         hn * hn = sqrt(2n+1)fn = zspec
!     here we want to mask speree(hn), rebuild zspec = hn^2 then fgscnm
!     -----------------------------------------------------------------
!        0. Initializations
 
!        0.3 Prepare the Legendre polynomials
 
IBFLEN=NDGNH*(2*NSMAX)
ITAG=MTAGFCE+4
IF (MYSETW==NPROCM(0)) THEN
  ZPNM0(:,:)=0.0_JPRB
  CALL TRANS_INQ(KRESOL=NRESOL,PRPNM=ZPNM0(1:NDGNH,1:2*NSMAX))
  DO JROC=1,NPRTRW-1
  ISENDSETA=MYSENDSET(NPRTRW,MYSETW,JROC)
  CALL SET2PE(ISEND,0,0,ISENDSETA,MYSETV)
  CALL MPL_SEND(ZPNM0(:,:),KDEST=NPRCIDS(ISEND),KTAG=ITAG, &
   & CDSTRING='SUJBCOVNOISE:')  
  ENDDO
ELSE
  CALL SET2PE(IRECV,0,0,NPROCM(0),MYSETV)
  CALL MPL_RECV(ZPNM0(:,:),KSOURCE=NPRCIDS(IRECV),KTAG=ITAG, &
   & KOUNT=IMSGLEN,CDSTRING='SUJBCOVNOISE:')  
  IF (IMSGLEN/=IBFLEN) CALL ABOR1('SUJBCOVNOISE : RECEIVED'//&
   & ' MESSAGE LENGTH OF WRONG SIZE')  
ENDIF
ZPNM0_TP(:,:)=TRANSPOSE(ZPNM0(:,:))

!     Loop on variables :

WRITE(NULOUT,*) ' Variables :'
WRITE(NULOUT,*) '     1 : unbalanced temperature and surface pressure'
WRITE(NULOUT,*) '     2 : vorticity'
WRITE(NULOUT,*) '     3 : unbalanced divergence'
WRITE(NULOUT,*) '     4 : specific humidity'

IVARMAX=4
IOMASTER=1

 CALL GSTATS(1991,0)
VAR_LOOP : DO JFIL=1,IVARMAX
 
  IF (JFIL==1) THEN
    IDIM = KLEV + 1
  ELSE
    IDIM = KLEV
  ENDIF

  ALLOCATE (ZCOVSP(IDIM,0:KNUMB-1))
  ALLOCATE (ZCOVGP(IDIM,NDGLG))
  ALLOCATE (ZCOVGPSQ(IDIM,NDGLG))
  ALLOCATE (ZPSE(IDIM,0:JB_STRUCT%CONFIG%NSMAXT))

  ZCOVSP  (:,:)=0.0_JPRB
  ZCOVGP  (:,:)=0.0_JPRB
  ZCOVGPSQ(:,:)=0.0_JPRB
  ZPSE    (:,:)=0.0_JPRB
 
!     Loop on levels

  IF (JFIL==1) THEN
    CLNAME='power_noise_T'
  ELSEIF (JFIL==2) THEN
    CLNAME='power_noise_VO'
  ELSEIF (JFIL==3) THEN
    CLNAME='power_noise_D'
  ELSEIF (JFIL==4) THEN
    CLNAME='power_noise_Q'
  ENDIF 

  IF (MYPROC==IOMASTER) THEN
    OPEN(UNIT=60,FILE=CLNAME,FORM='FORMATTED')
  ENDIF

  VAR_LEVEL : DO JLEV=1,IDIM

    IF (JFIL==1 .AND. JLEV==IDIM) THEN
      IF (MYPROC==IOMASTER) THEN
        CLOSE(60)      
        CLNAME='power_noise_SP'
        OPEN(UNIT=60,FILE=CLNAME,FORM='FORMATTED')
      ENDIF
    ELSE
      IF (MYPROC==IOMASTER) THEN
        WRITE(60,*)JLEV
      ENDIF
    ENDIF

    IF (JFIL==1) ZCOVSP(JLEV,:)=PCOVTPS(JLEV,JLEV,:)
    IF (JFIL==2) ZCOVSP(JLEV,:)=PCOVP  (JLEV,JLEV,:)
    IF (JFIL==3) ZCOVSP(JLEV,:)=PCOVD  (JLEV,JLEV,:)
    IF (JFIL==4) ZCOVSP(JLEV,:)=PCOVQ  (JLEV,JLEV,:)


!          2.2  Convert into gridpoint structure with inverse Legendre transform

    IOF=NSMAX+2
    DO JGL=1,NDGNH
      ZSYM=0._JPRB
      ZASY=0._JPRB
      DO JN=0,NSMAX,2
        ZSYM=ZSYM+ZPNM0_TP(IOF-JN,JGL)*ZCOVSP(JLEV,JN)
      ENDDO
      DO JN=1,NSMAX,2
        ZASY=ZASY+ZPNM0_TP(IOF-JN,JGL)*ZCOVSP(JLEV,JN)
      ENDDO
      ZCOVGP(JLEV,JGL)=ZSYM+ZASY
      ZCOVGP(JLEV,NDGLG+1-JGL)=ZSYM-ZASY
    ENDDO

!          2.3  Square the gridpoint structure
 
    ZCOVGPSQ(JLEV,:)=(ZCOVGP(JLEV,:)*ZCOVGP(JLEV,:))*2/(JB_STRUCT%WJBCONF%N_BGMEMBERS-2)
 
 !         2.4  Convert back to spectral repres. with direct Legendre transform
 
    IOF=NSMAX+2
    ZCOVSP(JLEV,:)=0.0_JPRB
    DO JGL=1,NDGLG/2
      ZSYM=ZCOVGPSQ(JLEV,JGL)+ZCOVGPSQ(JLEV,NDGLG+1-JGL)
      ZASY=ZCOVGPSQ(JLEV,JGL)-ZCOVGPSQ(JLEV,NDGLG+1-JGL)
      DO JN=0,NSMAX,2
        ZCOVSP(JLEV,JN)=ZCOVSP(JLEV,JN)+YRCSGLEG%RW(JGL)*ZPNM0_TP(IOF-JN,JGL)*ZSYM
      ENDDO
      DO JN=1,NSMAX,2
        ZCOVSP(JLEV,JN)=ZCOVSP(JLEV,JN)+YRCSGLEG%RW(JGL)*ZPNM0_TP(IOF-JN,JGL)*ZASY
      ENDDO
    ENDDO
 
!   2.5  Calculate the power spectrum  
    
    DO JN=0,JB_STRUCT%CONFIG%NSMAXT
      ZPSE(JLEV,JN)=ZCOVSP(JLEV,JN)
      IF (MYPROC==IOMASTER) THEN
        WRITE(60,*)ZPSE(JLEV,JN)
      ENDIF
    ENDDO

  ENDDO VAR_LEVEL

  IF (MYPROC==IOMASTER) THEN
    CLOSE(60)
  ENDIF

  DEALLOCATE (ZCOVSP)
  DEALLOCATE (ZCOVGP)
  DEALLOCATE (ZCOVGPSQ)
  DEALLOCATE (ZPSE)

  CALL GSTATS(1991,1)

ENDDO VAR_LOOP

! ------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUJBCOVNOISE',1,ZHOOK_HANDLE)
END SUBROUTINE SUJBCOVNOISE
