MODULE YOMCAIN

!**** *CAIN*      - CANONICAL INJECTION
!**** *CAININ*    - INVERSE CANONICAL INJECTION
!**** *CAINAD*    - ADJOINT CANONICAL INJECTION
!**** *CAININAD*  - INVERSE ADJOINT CANONICAL INJECTION

!     Purpose.
!     --------
!           CANONICAL INJECTION

!**   Interface.
!     ----------
!        CALL CAIN[IN][AD] (PVAZX)
!        CALL CAIN[IN][AD] (PVAZX,KSCALE)

!  If called without the KSCALE argument, then CAIN injects the control
!  vector into the SPA3, SPA2 and TOVSCVX arrays. If the KSCALE argument
!  is specified, then only the wavenumbers which have non-zero coefficients
!  at wavelet scale KSCALE are injected.

!        Explicit arguments :
!        --------------------
!                   PVAZX  : Control Vector (Array or a distributed vector)
!                   KSCALE : Wavelet scale

!        Implicit arguments :
!        --------------------
!        Among others: 
!        LELAM - key for Aladin Limited Area Model
!        here are shortly the relevant differences LAM versus ARP/IFS:
!        - spectral and control vectors carry as an extra segment the
!          coefficients of the mean zonal and meridional wind components
!          stored in SPA1. By convention, it was chosen that these
!          components would be stored in the control v. between SPA2 and
!          TOVSCVX
!        - the LAM works in bi-Fourier space (FFTs both in zonal and
!          meridional dir.) with an elliptic truncation to ensure isotropy.
!          NSMAX is the meridional truncation - NMSMAX is the zonal one
!        - the 0 spectral coefficients are along the m=0 column in the IFS,
!          while they are along one row in n=0 and one column in m=0 for 
!          Aladin. therefore, NESPZERO replaces NSPZERO in the zeroing.
!        - the filtering of the 0-coefficents out of the control v.,
!          which is done in the IFS and reflected in the ZMULM weighting,
!          is not done in the LAM -> ZMULM=1.
!        - so far, some technological differences:
!          * no TOVS control variable in LAM
!          * no wavelet Jb in LAM
!          * separated communication routine (E)GATHERSPA

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        Modified : 92-09-10 F.Bouttier reset to 0 outside control variable
!        Modified : 93-04-19 L.Labbe NCONF=821 : 2D model
!        Modified ; 95-06-06 L.Isaksen : Reordering of spectral arrays
!        Modified : 96-02-02 L.Isaksen : Message passing option added
!        Modified : 97-12-12 M.Fisher  : Collected routines into a module
!        Modified : 98-07-03 E.Andersson TOVS control variable
!        Modified : 2001-02-27 M.Fisher : HELPER routines removed to var/
!        Modified : 2001-02-27 M.Fisher : ECAIN etc. called froim CAIN etc.
!        01-10-31 : C. Fischer - merge with Aladin injections
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NCONF    ,LELAM
USE YOMCVA   , ONLY : NVAFRE   ,NVADIM  ,SCALP    ,SCALP_DV ,NVAFIE   ,&
                      &NVATOV
USE YOMLUN   , ONLY : NULOUT
USE YOM_DISTRIBUTED_VECTORS


IMPLICIT NONE


PRIVATE
PUBLIC CAIN, CAININ, CAINAD, CAININAD

INTERFACE CAIN
MODULE PROCEDURE CAIN_ARRAY, CAIN_DISTVEC,CAIN_SCALE_DISTVEC
END INTERFACE

INTERFACE CAININ
MODULE PROCEDURE CAININ_ARRAY, CAININ_DISTVEC,CAININ_SCALE_DISTVEC
END INTERFACE

INTERFACE CAINAD
MODULE PROCEDURE CAINAD_ARRAY, CAINAD_DISTVEC,CAINAD_SCALE_DISTVEC
END INTERFACE

INTERFACE CAININAD
MODULE PROCEDURE CAININAD_ARRAY, CAININAD_DISTVEC,CAININAD_SCALE_DISTVEC
END INTERFACE

CONTAINS

SUBROUTINE CAIN_DISTVEC (PVAZX)
  TYPE (distributed_vector), INTENT(INOUT) :: PVAZX
  REAL_B :: ZVAZX(NVAFIE*NVAFRE+NVATOV)


  IF (PVAZX%global_length  /=  NVAFIE*NVAFRE+NVATOV) THEN
    WRITE (NULOUT,*) 'PVAZX%global_length=',PVAZX%global_length,&
     &' NVADIM=',NVADIM,' NVAFIE=',NVAFIE,' NVAFRE=',NVAFRE,' NVATOV=',NVATOV
    CALL ABOR1 ('CAIN CALLED WITH VECTOR OF WRONG LENGTH')
  ENDIF

!     2.1   ADJOINT OF CAINAD IF SCALP=0.
!           -----------------------------

  IF (NCONF/100 /= 1.AND.NCONF /= 801) THEN
    WHERE(SCALP_DV%LOCAL(:) == _ZERO_) PVAZX%LOCAL(:)=0
  ENDIF

  ZVAZX(:) = PVAZX
  CALL CAIN_SCALE_HELPER (ZVAZX,0)

  RETURN
END SUBROUTINE CAIN_DISTVEC

SUBROUTINE CAIN_ARRAY (PVAZX)
  REAL_B, INTENT(INOUT) :: PVAZX(NVAFIE*NVAFRE+NVATOV)

!     2.1   ADJOINT OF CAINAD IF SCALP=0.
!           -----------------------------


  IF (NCONF/100 /= 1.AND.NCONF /= 801) THEN
    WHERE (SCALP(:) == _ZERO_) PVAZX(:)=_ZERO_
  ENDIF

  CALL CAIN_SCALE_HELPER (PVAZX,0)

  RETURN
END SUBROUTINE CAIN_ARRAY

SUBROUTINE CAIN_SCALE_DISTVEC (PVAZX,KSCALE)
  TYPE (distributed_vector), INTENT(INOUT) :: PVAZX
  INTEGER_M,                   INTENT(IN)    :: KSCALE
  REAL_B :: ZVAZX(NVADIM)

  IF (LELAM) THEN
    CALL ABOR1 ('CAIN NOT CODED FOR ALADIN WAVELET JB')
  ENDIF

  IF (PVAZX%global_length  /=  NVADIM) THEN
    WRITE (NULOUT,*) 'PVAZX%global_length=',PVAZX%global_length,&
     &' NVADIM=',NVADIM
    CALL ABOR1 ('CAIN CALLED WITH VECTOR OF WRONG LENGTH')
  ENDIF

!     2.1   ADJOINT OF CAINAD IF SCALP=0.
!           -----------------------------

  IF (NCONF/100 /= 1.AND.NCONF /= 801) THEN
    WHERE(SCALP_DV%LOCAL(:) == _ZERO_) PVAZX%LOCAL(:)=0
  ENDIF

  ZVAZX(:) = PVAZX
  CALL CAIN_SCALE_HELPER (ZVAZX,KSCALE)

  RETURN
END SUBROUTINE CAIN_SCALE_DISTVEC

SUBROUTINE CAININ_DISTVEC (PVAZX)
  TYPE (distributed_vector), INTENT(INOUT) :: PVAZX


  IF (PVAZX%global_length  /=  NVAFIE*NVAFRE+NVATOV) THEN
    WRITE (NULOUT,*) 'PVAZX%global_length=',PVAZX%global_length,&
     &' NVADIM=',NVADIM,' NVAFIE=',NVAFIE,' NVAFRE=',NVAFRE,&
     &' NVATOV=',NVATOV
    CALL ABOR1 ('CAININ CALLED WITH VECTOR OF WRONG LENGTH')
  ENDIF

  CALL CAININ_SCALE_HELPER (PVAZX%local,PVAZX%local_start,PVAZX%local_end,0)
  RETURN
END SUBROUTINE CAININ_DISTVEC

SUBROUTINE CAININ_ARRAY (PVAZX)
  REAL_B,    INTENT(OUT) :: PVAZX(NVAFIE*NVAFRE+NVATOV)


  CALL CAININ_SCALE_HELPER (PVAZX,1,NVAFIE*NVAFRE+NVATOV,0)
  RETURN
END SUBROUTINE CAININ_ARRAY

SUBROUTINE CAININ_SCALE_DISTVEC (PVAZX,KSCALE)
  TYPE (distributed_vector), INTENT(INOUT) :: PVAZX
  INTEGER_M                  , INTENT(IN)    :: KSCALE

  IF (LELAM) THEN
    CALL ABOR1 ('CAININ NOT CODED FOR ALADIN WAVELET JB')
  ENDIF

  IF (PVAZX%global_length  /=  NVADIM) THEN
    WRITE (NULOUT,*) 'PVAZX%global_length=',PVAZX%global_length,&
     &' NVADIM=',NVADIM
    CALL ABOR1 ('CAININ_SCALE CALLED WITH WRONG LENGTH VECTOR')
  ENDIF

  CALL CAININ_SCALE_HELPER (PVAZX%local,PVAZX%local_start,&
   &PVAZX%local_end,KSCALE)
  RETURN
END SUBROUTINE CAININ_SCALE_DISTVEC

SUBROUTINE CAINAD_DISTVEC (PVAZG)
  TYPE (distributed_vector), INTENT(INOUT) :: PVAZG


  IF (PVAZG%global_length  /=  NVAFIE*NVAFRE+NVATOV) THEN
    WRITE (NULOUT,*) 'PVAZG%global_length=',PVAZG%global_length,&
     &' NVADIM=',NVADIM,' NVAFIE=',NVAFIE,' NVAFRE=',NVAFRE,&
     &' NVATOV=',NVATOV
    CALL ABOR1 ('CAINAD CALLED WITH VECTOR OF WRONG LENGTH')
  ENDIF

  CALL CAINAD_SCALE_HELPER (PVAZG%local,PVAZG%local_start,PVAZG%local_end, &
                          & 0,SCALP_DV%local)
  RETURN
END SUBROUTINE CAINAD_DISTVEC

SUBROUTINE CAINAD_ARRAY (PVAZG)
  REAL_B,    INTENT(INOUT) :: PVAZG(NVAFIE*NVAFRE+NVATOV)


  CALL CAINAD_SCALE_HELPER (PVAZG,1,NVAFIE*NVAFRE+NVATOV,0,SCALP)
  RETURN
END SUBROUTINE CAINAD_ARRAY

SUBROUTINE CAINAD_SCALE_DISTVEC (PVAZG,KSCALE)
  TYPE (distributed_vector), INTENT(INOUT) :: PVAZG
  INTEGER_M                  , INTENT(IN)    :: KSCALE

  IF (LELAM) THEN
    CALL ABOR1 ('CAINAD NOT CODED FOR ALADIN WAVELET JB')
  ENDIF

  IF (PVAZG%global_length  /=  NVADIM) THEN
    WRITE (NULOUT,*) 'PVAZG%global_length=',PVAZG%global_length,&
     &' NVADIM=',NVADIM
    CALL ABOR1 ('CAINAD_SCALE CALLED WITH WRONG LENGTH VECTOR')
  ENDIF

  CALL CAINAD_SCALE_HELPER (PVAZG%local,PVAZG%local_start,PVAZG%local_end, &
                          & KSCALE,SCALP_DV%local)

  RETURN
END SUBROUTINE CAINAD_SCALE_DISTVEC

SUBROUTINE CAININAD_DISTVEC (PVAZG)
  TYPE (distributed_vector), INTENT(IN) :: PVAZG
  REAL_B :: ZVAZG(NVAFIE*NVAFRE+NVATOV)


  IF (PVAZG%global_length  /=  NVAFIE*NVAFRE+NVATOV) THEN
    WRITE (NULOUT,*) 'PVAZG%global_length=',PVAZG%global_length,&
     &' NVADIM=',NVADIM,' NVAFIE=',NVAFIE,' NVAFRE=',NVAFRE,&
     &' NVATOV=',NVATOV
    CALL ABOR1 ('CAININAD CALLED WITH VECTOR OF WRONG LENGTH')
  ENDIF

  ZVAZG(:) = PVAZG
  CALL CAININAD_SCALE_HELPER (ZVAZG,0)
  RETURN
END SUBROUTINE CAININAD_DISTVEC

SUBROUTINE CAININAD_ARRAY (PVAZG)
  REAL_B,    INTENT(IN) :: PVAZG(NVAFIE*NVAFRE+NVATOV)


  CALL CAININAD_SCALE_HELPER (PVAZG,0)
  RETURN
END SUBROUTINE CAININAD_ARRAY

SUBROUTINE CAININAD_SCALE_DISTVEC (PVAZG,KSCALE)
  TYPE (distributed_vector), INTENT(IN) :: PVAZG
  INTEGER_M,                   INTENT(IN) :: KSCALE
  REAL_B :: ZVAZG(NVADIM)

  IF (LELAM) THEN
    CALL ABOR1 ('CAININAD NOT CODED FOR ALADIN WAVELET JB')
  ENDIF

  IF (PVAZG%global_length  /=  NVADIM) THEN
    WRITE (NULOUT,*) 'PVAZG%global_length=',PVAZG%global_length,&
     &' NVADIM=',NVADIM
    CALL ABOR1 ('CAININAD_SCALE CALLED WITH WRONG LENGTH VECT')
  ENDIF

  ZVAZG(:) = PVAZG
  CALL CAININAD_SCALE_HELPER (ZVAZG,KSCALE)
  RETURN
END SUBROUTINE CAININAD_SCALE_DISTVEC

END MODULE YOMCAIN
