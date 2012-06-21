      SUBROUTINE SUFKAP

!**** *SUFKAP*  - Initialize parameters for the predictability model

!     Purpose.
!     --------
!        Initialization.

!**   Interface.
!     ----------
!        *CALL* *SUFKAP

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        Input  : namelist NAMKAP
!        Output : common YOMKAP

!     Method.
!     -------
!         None.

!     Externals.
!     ----------
!         None.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Meteo-France/GMAP internal documentation

!     Author.
!     -------
!        Y.Bouteloup and F.Bouttier *METEO-FRANCE* 2 June 1993

!     Modifications.
!     --------------
!        Original 93-06-02
!     ------------------------------------------------------------------

      USE YOMCT0B  , ONLY : LECMWF
      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMKAP   , ONLY : JPARLOC  ,NPARLOC  ,NSPECIF  ,MLOCDEF  ,
     &            NDIMLOC  ,NPARACOV ,NSELTRAJ ,LVARONLY ,LEXPCOV  ,
     &            LCHKPRO  ,LCHKADJ

      IMPLICIT LOGICAL (L)
#include "namkap.h"
!     ------------------------------------------------------------------

!*       1.    Initialize default values
!              -------------------------


!        1.1 Set implicit default values

!      Reset arrays
      DO JJ=1,JPARLOC
        DO JK=1,4
          MLOCDEF(JK,JJ)=0
        ENDDO
      ENDDO
!      Control of predictability model
      NPARLOC=0
      NSPECIF=0
      MLOCDEF(1,1)=0
      MLOCDEF(2,1)=0
      MLOCDEF(3,1)=0
      MLOCDEF(4,1)=0
      NPARACOV=0
      NSELTRAJ=0
      LVARONLY=.TRUE.
      LEXPCOV=.TRUE.
      LCHKPRO=.TRUE.
      LCHKADJ=.TRUE.

!        1.2 Modify default values according to LECMWF


      IF (LECMWF) THEN
      ELSE
      ENDIF

!        1.3 Compute secondary parameters

      NDIMLOC=0

!     ------------------------------------------------------------------

!*       2.    Read and display actual values
!              ------------------------------

      CALL POSNAM(NULNAM,'NAMKAP')
      READ(NULNAM,NAMKAP)
      WRITE(NULOUT,*) '------------------------------------------------'
      WRITE(NULOUT,*) 'SUFKAP - Local predictability model'

      WRITE(NULOUT,*) '---------------------------------------------'
      RETURN
      END SUBROUTINE SUFKAP
