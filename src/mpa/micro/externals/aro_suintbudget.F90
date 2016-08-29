!     ######spl
SUBROUTINE ARO_SUINTBUDGET(KLON,KLEV,KSTEP,KFDIA,PQDM,PEXNREFM,PCPM)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK

!     Purpose.
!     --------
!            Setup for interface between MNH budget and DDH flexible data flow
!            Stores PRHODj, PQDM and EXNER into module in ALadin shape
!            Called at each time step before MNH's physics
!**   Interface.
!     ----------
!

!        Explicit arguments :
!        --------------------
!       KLON
!       KLEV
!       KSTEP
!       KFDIA
!       PRHODJ  rho/g
!       PQDM
!       PEXNREFM  exner
!       PCPM    cp
!        Implicit arguments :
!        --------------------
!       TCON1,TCON2,TCON3 for conversion from MNH variables to budget ones
!     TCON1=1.
!     TCON2= PQDM
!     TCON3=EXNERFM*PCPM
!     Reference.
!     ----------
!     See DDH documentation
!
!     Author.
!     -------
!        O.Riviere

!     Modifications.
!     --------------
!        Original :    21-06-08
!
!     ------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!

USE MODDB_INTBUDGET,ONLY:TCON1,TCON2,TCON3,TVARSM,TAB_VARMULT,NLON
USE DDH_MIX,ONLY: NPROMADDH
USE OML_MOD, ONLY :  OML_NUM_THREADS, OML_MY_THREAD
!
IMPLICIT NONE
!
!*       0.1   declarations of argument
!
!
INTEGER,INTENT(IN)  :: KSTEP
INTEGER,INTENT(IN)  :: KLON
INTEGER,INTENT(IN)  :: KLEV
INTEGER,INTENT(IN)  :: KFDIA
REAL, DIMENSION(KLON,KLEV),   INTENT(IN)  :: PQDM        !
REAL, DIMENSION(KLON,KLEV),   INTENT(IN)  :: PCPM        !
REAL, DIMENSION(KLON,1,KLEV),   INTENT(IN)  :: PEXNREFM     ! Exner function



!
!
!*       0.2   Declarations of local variables :
!

REAL, DIMENSION(KLON,KLEV):: ZEXNREFM
INTEGER:: IINCR
INTEGER:: JVAR
INTEGER:: ITHREAD
!
!-------------------------------------------------------------------------------
!       1. ALLOCATES RHODJ,QDM AND EXNREFM AT FIRST TSTEP+
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('ARO_SUINTBUDGET',0,ZHOOK_HANDLE)

! NLON=KLON ! moved to inside OMP CRITICAL

ITHREAD=OML_MY_THREAD()

IF (KSTEP .EQ. 0 ) THEN
!$OMP CRITICAL (ARO_SUINTBUDGET_LOCK)
  NLON=KLON
  IF( .NOT. ALLOCATED(TCON1)) THEN
    ALLOCATE(TCON1(KLON,KLEV,OML_NUM_THREADS()))
    ALLOCATE(TCON2(KLON,KLEV,OML_NUM_THREADS()))
    ALLOCATE(TCON3(KLON,KLEV,OML_NUM_THREADS()))
    ALLOCATE(TVARSM(KLON,1,KLEV,13,OML_NUM_THREADS()))
    NPROMADDH=KLON
  ENDIF
!$OMP END CRITICAL (ARO_SUINTBUDGET_LOCK)
ENDIF

!
!*       2.     STORES PRHODJ,PQDM AND PEXNREFM INTO MODULE
!          --------------------------------------------


IINCR=-1


!CALL INVERT_VLEV(1,KLON,KLEV,IINCR,ZEXNREFM,PEXNREFM)
ZEXNREFM(:,:)=PEXNREFM(:,1,:)

TVARSM(:,:,:,:,ITHREAD)=0.
TCON1(:,:,ITHREAD)=0.
TCON2(:,:,ITHREAD)=0.
TCON3(:,:,ITHREAD)=0.

TCON1(1:KFDIA,:,ITHREAD)=1.
TCON2(1:KFDIA,:,ITHREAD)=PQDM(1:KFDIA,:)
TCON3(1:KFDIA,:,ITHREAD)=PCPM(1:KFDIA,:)*ZEXNREFM(1:KFDIA,:)


!3. ALLOCATES POINTER VARMULT
!--------------------------------------------------------
! 1=U,2=V,3=W,4=TH,5=TKE,6=RV,7=RC,8=RR,9=RI,10=RS,11=RG,12=RH,13=SV

DO JVAR=1,3
  TAB_VARMULT(JVAR)%VARMULT=>TCON1(:,:,:)
ENDDO
TAB_VARMULT(4)%VARMULT=>TCON3(:,:,:)
TAB_VARMULT(5)%VARMULT=>TCON1(:,:,:)
DO JVAR=6,12
  TAB_VARMULT(JVAR)%VARMULT=>TCON2(:,:,:)
ENDDO
TAB_VARMULT(13)%VARMULT=>TCON1(:,:,:)


IF (LHOOK) CALL DR_HOOK('ARO_SUINTBUDGET',1,ZHOOK_HANDLE)
END SUBROUTINE ARO_SUINTBUDGET
