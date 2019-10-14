!     ######spl
SUBROUTINE ARO_SUINTBUDGET_OMP(KLON,KLEV,KSTEP,PCON1,PCON2,PCON3,YDDDH)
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

<<<<<<< HEAD
=======

>>>>>>> mf-CY46T1_bf.02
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
!        F. Voitus

!     Modifications.
!     --------------
!        Original :    18-09-17
!
!     ------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
<<<<<<< HEAD
=======
USE MODDB_INTBUDGET,ONLY: NLON
>>>>>>> mf-CY46T1_bf.02
USE DDH_MIX,ONLY: NPROMADDH, TYP_DDH
!
IMPLICIT NONE
!
!*       0.1   declarations of argument
!
!
TYPE(TYP_DDH),   INTENT(INOUT) :: YDDDH
INTEGER,         INTENT(IN)    :: KSTEP
INTEGER,         INTENT(IN)    :: KLON
INTEGER,         INTENT(IN)    :: KLEV
REAL,            TARGET        :: PCON1(KLON,KLEV)
REAL,            TARGET        :: PCON2(KLON,KLEV)
REAL,            TARGET        :: PCON3(KLON,KLEV)

!
!
!*       0.2   Declarations of local variables :
!

INTEGER:: JVAR
!
!-------------------------------------------------------------------------------
!       1. ALLOCATES RHODJ,QDM AND EXNREFM AT FIRST TSTEP+
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('ARO_SUINTBUDGET',0,ZHOOK_HANDLE)

NPROMADDH=KLON
<<<<<<< HEAD
=======
NLON=KLON
>>>>>>> mf-CY46T1_bf.02

!
!*       2.     STORES PRHODJ,PQDM AND PEXNREFM INTO MODULE
!          --------------------------------------------

YDDDH%RVARSM(:,:,:,:) = 0.0_JPRB

!3. ALLOCATES POINTER VARMULT
!--------------------------------------------------------
! 1=U,2=V,3=W,4=TH,5=TKE,6=RV,7=RC,8=RR,9=RI,10=RS,11=RG,12=RH,13=SV

<<<<<<< HEAD
YDDDH%YVARMULT(1)%CNAME  = "UU"
YDDDH%YVARMULT(2)%CNAME  = "VV"
YDDDH%YVARMULT(3)%CNAME  = "WW"
YDDDH%YVARMULT(4)%CNAME  = "CT"
YDDDH%YVARMULT(5)%CNAME  = "KK"
YDDDH%YVARMULT(6)%CNAME  = "QV"
YDDDH%YVARMULT(7)%CNAME  = "QL"
YDDDH%YVARMULT(8)%CNAME  = "QR"
YDDDH%YVARMULT(9)%CNAME  = "QI"
YDDDH%YVARMULT(10)%CNAME = "QS"
YDDDH%YVARMULT(11)%CNAME = "QG"
YDDDH%YVARMULT(12)%CNAME = "QH"
YDDDH%YVARMULT(13)%CNAME = "SV"
=======
>>>>>>> mf-CY46T1_bf.02

DO JVAR=1,3
  YDDDH%YVARMULT(JVAR)%RVAL=>PCON1(:,:)
ENDDO
YDDDH%YVARMULT(4)%RVAL=>PCON3(:,:)
YDDDH%YVARMULT(5)%RVAL=>PCON1(:,:)
DO JVAR=6,12
  YDDDH%YVARMULT(JVAR)%RVAL=>PCON2(:,:)
ENDDO
YDDDH%YVARMULT(13)%RVAL=>PCON1(:,:)


IF (LHOOK) CALL DR_HOOK('ARO_SUINTBUDGET_OMP',1,ZHOOK_HANDLE)
END SUBROUTINE ARO_SUINTBUDGET_OMP
