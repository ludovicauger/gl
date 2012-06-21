SUBROUTINE SUDIL(KNSMAX,KNSMIN,KDGL,KDGNH &
                 &,KULDILA,KULCONT,KULOUT,PSTRET &
                 &,LDIMST,KNIMES,KFACTM)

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

!     ------------------------------------------------------------------
#endif


#include "tsmbkind.h"
#include "hugekind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDGL
INTEGER_M :: KDGNH
INTEGER_M :: KFACTM
INTEGER_M :: KNIMES
INTEGER_M :: KNSMAX
INTEGER_M :: KNSMIN
INTEGER_M :: KULCONT
INTEGER_M :: KULDILA
INTEGER_M :: KULOUT

!     DUMMY LOGICAL SCALARS
LOGICAL LDIMST

!     DUMMY REAL SCALARS
REAL_B :: PSTRET



!     ------------------------------------------------------------------
REAL_H :: DLMU(KDGL),DLSINTA(KDGL)
REAL_H :: DLPNM(0:KNSMIN,0:KNSMIN)
REAL_H :: DLA(0:KNSMIN),DLI(0:KNSMIN)
REAL_H :: DLPNMX(0:KNSMAX,0:KNSMAX)
REAL_H :: DLAX(0:KNSMAX),DLIX(0:KNSMAX)
REAL_H :: DLSIN,DLTAN
!     ZPNM : Legendre polynomials, small truncation (KNSMIN).
REAL_B :: ZPNM(KDGL,(KNSMIN+1)*(KNSMIN+2)/2)
!     ZPNMX: Legendre polynomials, large troncation (KNSMAX).
REAL_B :: ZPNMX(KDGNH,(KNSMIN+1)*(KNSMIN+2)/2+(KNSMAX-KNSMIN)*(KNSMIN+1))
REAL_B :: ZMU(KDGL),ZW(KDGL),ZMAPP(KDGL)
!     IRDEB: the address of the Legendre Polynomial ZPNM(n,m) is :
!            ZPNM(.,IRDEB(m)+KNSMIN-n).
INTEGER_M :: IRDEB(0:KNSMIN)
!     IRDEBX: the address of the Legendre Polynomial ZPNMX(n,m) is :
!             ZPNMX(.,IRDEBX(m)+KNSMAX-n).
INTEGER_M :: IRDEBX(0:KNSMIN)

INTEGER_M, PARAMETER :: JPKS=KIND(ZMU)
INTEGER_M, PARAMETER :: JPKD=KIND(DLMU)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IGLS, INAR, INARI, IQUAD, IRP, ISE, JGL, JM, JN


!     ------------------------------------------------------------------

!*        1. Initialisations.
!            ----------------

IF (KDGL /= 2*KDGNH) THEN
  CALL ABOR1(' IN SUDIL IT IS NECESSARY TO HAVE KDGL=2*KDGNH.')
ENDIF

IQUAD=1
DLTAN=(_ONE_-REAL(PSTRET,JPKD)**2)/(_ONE_+REAL(PSTRET,JPKD)**2)
DLSIN=_TWO_*REAL(PSTRET,JPKD)/(_ONE_+REAL(PSTRET,JPKD)**2)

DO JM=0,KNSMIN
  IRDEB(JM)=1+(KNSMIN+1)*(KNSMIN+2)/2-(KNSMIN+1-JM)*(KNSMIN+2-JM)/2
  IRDEBX(JM)=1+(KNSMAX+1)*(KNSMAX+2)/2-(KNSMAX+1-JM)*(KNSMAX+2-JM)/2
ENDDO

CALL SUGAW(KULOUT,IQUAD,KDGL,ZMU,DLMU,ZW)

!     ------------------------------------------------------------------

!*        2. Computes Legendre Polynomials for troncature KNSMIN.
!            ----------------------------------------------------

!         2.1 Computation of Legendre polynomials for troncature KNSMIN.

DO JGL=1,KDGNH
  DLSINTA(JGL)=(DLTAN+DLMU(JGL))/(_ONE_+DLTAN*DLMU(JGL))
  ZMAPP(JGL)=REAL((DLSIN/(_ONE_+DLTAN*DLMU(JGL)))**2,JPKS)
ENDDO
DO JGL=1,KDGNH
  IGLS=2*KDGNH-JGL+1
  DLSINTA(IGLS)=(DLTAN-DLMU(JGL))/(_ONE_-DLTAN*DLMU(JGL))
  ZMAPP(IGLS)=REAL((DLSIN/(_ONE_-DLTAN*DLMU(JGL)))**2,JPKS)
ENDDO

CALL SUPLIS(KNSMIN,KNSMIN,KDGL,DLSINTA,.TRUE.,ZPNM,DLPNM,DLA,DLI)

!         2.2 Computation of Legendre polynomials for troncature KNSMAX,
!             then multiplication by Gauss weights.

CALL SUPLIS(KNSMIN,KNSMAX,KDGNH,DLMU(1),.TRUE.,ZPNMX,DLPNMX,DLAX,DLIX)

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
            &KNIMES,INAR,INARI)
CALL LFIAFM(IRP,KULCONT,KFACTM)
CALL LFIOUV(IRP,KULCONT,.TRUE.,'MATCONT','NEW',.TRUE.,LDIMST,&
            &KNIMES,INAR,INARI)

!     Auto-documentation :
CALL LFIINTECR(IRP,KULDILA,'NSMIN',KNSMIN,1)
CALL LFIINTECR(IRP,KULDILA,'NSMAX',KNSMAX,1)
CALL LFIECR(IRP,KULDILA,'RSTRET',PSTRET,1)
CALL LFIINTECR(IRP,KULCONT,'NSMIN',KNSMIN,1)
CALL LFIINTECR(IRP,KULCONT,'NSMAX',KNSMAX,1)
CALL LFIECR(IRP,KULCONT,'RSTRET',PSTRET,1)

DO JM=0,KNSMIN

  CALL DILAT(JM,KNSMAX,KNSMIN,KULDILA,KULCONT,KULOUT,&
   &KDGNH,ZPNM(1,IRDEB(JM)),ZMAPP,ZPNMX(1,IRDEBX(JM)) )

ENDDO

CALL LFIFER(IRP,KULDILA,'KEEP')
CALL LFIFER(IRP,KULCONT,'KEEP')

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUDIL



