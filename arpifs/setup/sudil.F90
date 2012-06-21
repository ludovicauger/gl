SUBROUTINE SUDIL(KNSMAX,KNSMIN,KDGL,KDGNH,&
 & KULDILA,KULCONT,KULOUT,PSTRET,&
 & LDIMST,KNIMES,KFACTM)  

#ifdef DOC

!**** *SUDIL* - Manage computation of dilatation matrix.

!      Purpose.
!      --------
!               Prepares and manage the computation of the dilatation
!           matrix used in the Schmidt transform.
!**    Interface.
!      ----------
!         *CALL *SUDIL*

!      Explicit arguments.
!      -------------------
!            KNSMAX  - Larger truncation                            (input)
!            KNSMIN  - Smaller truncation                           (input)
!            KDGL    - Number of latitudes (must be an even number) (input)
!            KDGNH   - KDGL/2                                       (input)
!            KULDILA - Logical unit for dilatation matrix           (input)
!            KULCONT - Logical unit for contraction matrix          (input)
!            KULOUT  - Logical unit for prints                      (input)
!            PSTRET  - Stretching factor                            (input)
!            LDIMST  - Option of statistics prints when closing     (input)
!                       files containing dilatation matrices.
!            KNIMES  - Mail level for this file.                    (input)
!            KFACTM  - Multiplication factor for this file.         (input)

!      Implicit arguments.
!      -------------------

!      Method.
!      -------
!         See documentation.

!      Reference.
!      ----------
!         Arpege note 19 (in French).

!      Externals.
!      ---------
!         Calls SUPLIS,DILAT,LFIAFM,LFIOUV,LFIFER.
!         Called by SU0YOMB.

!      Author.
!      -------
!         Michel Rochas, DMN.

!      Modifications.
!      --------------
!         Original : 91-01-28.
!         Philippe Courtier: 91-08-07 : Changes the Legendre polynomials
!                                       mapping.
!         D. Giard : 92-12-08 : options when opening LFI files.
!         D. Giard : 93-04-01 : NPM --> NPMS
!         K. YESSAD: 93-05-11 : cleaning, comments put into English.
!         K. YESSAD: 93-07-30 : Call to SUPLIS to compute Legendre
!                               polynomials.
!      R. El Khatib: 97-12-03 : portability of LFI
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND2  ,ONLY : JPRH

IMPLICIT NONE

INTEGER(KIND=JPIM)               :: KNSMAX ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KNSMIN ! UNDETERMINED INTENT
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGNH 
INTEGER(KIND=JPIM)               :: KULDILA ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KULCONT ! UNDETERMINED INTENT
INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 
REAL(KIND=JPRB)                  :: PSTRET ! UNDETERMINED INTENT
LOGICAL                          :: LDIMST ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KNIMES ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KFACTM ! UNDETERMINED INTENT
!     ------------------------------------------------------------------
REAL(KIND=JPRH) :: Z_DLMU(KDGL),Z_DLSINTA(KDGL)
REAL(KIND=JPRH) :: Z_DLPNM(0:KNSMIN,0:KNSMIN)
REAL(KIND=JPRH) :: Z_DLA(0:KNSMIN),Z_DLI(0:KNSMIN)
REAL(KIND=JPRH) :: Z_DLPNMX(0:KNSMAX,0:KNSMAX)
REAL(KIND=JPRH) :: Z_DLAX(0:KNSMAX),Z_DLIX(0:KNSMAX)
REAL(KIND=JPRH) :: Z_DLSIN,Z_DLTAN
!     ZPNM : Legendre polynomials, small truncation (KNSMIN).
REAL(KIND=JPRB) :: ZPNM(KDGL,(KNSMIN+1)*(KNSMIN+2)/2)
!     ZPNMX: Legendre polynomials, large troncation (KNSMAX).
REAL(KIND=JPRB) :: ZPNMX(KDGNH,(KNSMIN+1)*(KNSMIN+2)/2+(KNSMAX-KNSMIN)*(KNSMIN+1))
REAL(KIND=JPRB) :: ZMU(KDGL),ZW(KDGL),ZMAPP(KDGL)
!     IRDEB: the address of the Legendre Polynomial ZPNM(n,m) is :
!            ZPNM(.,IRDEB(m)+KNSMIN-n).
INTEGER(KIND=JPIM) :: IRDEB(0:KNSMIN)
!     IRDEBX: the address of the Legendre Polynomial ZPNMX(n,m) is :
!             ZPNMX(.,IRDEBX(m)+KNSMAX-n).
INTEGER(KIND=JPIM) :: IRDEBX(0:KNSMIN)

INTEGER(KIND=JPIM), PARAMETER :: JPKS=KIND(ZMU)
INTEGER(KIND=JPIM), PARAMETER :: JPKD=KIND(Z_DLMU)

INTEGER(KIND=JPIM) :: IGLS, INAR, INARI, IRP, ISE, JGL, JM, JN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "dilat.intfb.h"
#include "sugaw.intfb.h"
#include "suplis.intfb.h"

!     ------------------------------------------------------------------

!*        1. Initialisations.
!            ----------------

IF (LHOOK) CALL DR_HOOK('SUDIL',0,ZHOOK_HANDLE)
IF (KDGL /= 2*KDGNH) THEN
  CALL ABOR1(' IN SUDIL IT IS NECESSARY TO HAVE KDGL=2*KDGNH.')
ENDIF

Z_DLTAN=(1.0_JPRB-REAL(PSTRET,JPKD)**2)/(1.0_JPRB+REAL(PSTRET,JPKD)**2)
Z_DLSIN=2.0_JPRB*REAL(PSTRET,JPKD)/(1.0_JPRB+REAL(PSTRET,JPKD)**2)

DO JM=0,KNSMIN
  IRDEB(JM)=1+(KNSMIN+1)*(KNSMIN+2)/2-(KNSMIN+1-JM)*(KNSMIN+2-JM)/2
  IRDEBX(JM)=1+(KNSMAX+1)*(KNSMAX+2)/2-(KNSMAX+1-JM)*(KNSMAX+2-JM)/2
ENDDO

CALL SUGAW(KULOUT,KDGL,ZMU,Z_DLMU,ZW)

!     ------------------------------------------------------------------

!*        2. Computes Legendre Polynomials for troncature KNSMIN.
!            ----------------------------------------------------

!         2.1 Computation of Legendre polynomials for troncature KNSMIN.

DO JGL=1,KDGNH
  Z_DLSINTA(JGL)=(Z_DLTAN+Z_DLMU(JGL))/(1.0_JPRB+Z_DLTAN*Z_DLMU(JGL))
  ZMAPP(JGL)=REAL((Z_DLSIN/(1.0_JPRB+Z_DLTAN*Z_DLMU(JGL)))**2,JPKS)
ENDDO
DO JGL=1,KDGNH
  IGLS=2*KDGNH-JGL+1
  Z_DLSINTA(IGLS)=(Z_DLTAN-Z_DLMU(JGL))/(1.0_JPRB-Z_DLTAN*Z_DLMU(JGL))
  ZMAPP(IGLS)=REAL((Z_DLSIN/(1.0_JPRB-Z_DLTAN*Z_DLMU(JGL)))**2,JPKS)
ENDDO

CALL SUPLIS(KNSMIN,KNSMIN,KDGL,Z_DLSINTA,.TRUE.,ZPNM,Z_DLPNM,Z_DLA,Z_DLI)

!         2.2 Computation of Legendre polynomials for troncature KNSMAX,
!             then multiplication by Gauss weights.

CALL SUPLIS(KNSMIN,KNSMAX,KDGNH,Z_DLMU(1),.TRUE.,ZPNMX,Z_DLPNMX,Z_DLAX,Z_DLIX)

ISE=0
DO JM=0,KNSMIN
  DO JN=KNSMAX,JM,-1
    ISE=ISE+1
    DO JGL=1,KDGNH
      ZPNMX(JGL,ISE)=ZPNMX(JGL,ISE)*ZW(JGL)
    ENDDO
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*        3. Computes matrix.
!            ----------------

IRP=0
INARI=0
INAR=KNSMIN+1
CALL LFIAFM(IRP,KULDILA,KFACTM)
CALL LFIOUV(IRP,KULDILA,.TRUE.,'MATDILA','NEW',.TRUE.,LDIMST,&
 & KNIMES,INAR,INARI)  
CALL LFIAFM(IRP,KULCONT,KFACTM)
CALL LFIOUV(IRP,KULCONT,.TRUE.,'MATCONT','NEW',.TRUE.,LDIMST,&
 & KNIMES,INAR,INARI)  

!     Auto-documentation :
CALL LFIINTECR(IRP,KULDILA,'NSMIN',KNSMIN,1)
CALL LFIINTECR(IRP,KULDILA,'NSMAX',KNSMAX,1)
CALL LFIECR(IRP,KULDILA,'RSTRET',PSTRET,1)
CALL LFIINTECR(IRP,KULCONT,'NSMIN',KNSMIN,1)
CALL LFIINTECR(IRP,KULCONT,'NSMAX',KNSMAX,1)
CALL LFIECR(IRP,KULCONT,'RSTRET',PSTRET,1)

DO JM=0,KNSMIN

  CALL DILAT(JM,KNSMAX,KNSMIN,KULDILA,KULCONT,KULOUT,&
   & KDGNH,ZPNM(1,IRDEB(JM)),ZMAPP,ZPNMX(1,IRDEBX(JM)) )  

ENDDO

CALL LFIFER(IRP,KULDILA,'KEEP')
CALL LFIFER(IRP,KULCONT,'KEEP')

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUDIL',1,ZHOOK_HANDLE)
END SUBROUTINE SUDIL

