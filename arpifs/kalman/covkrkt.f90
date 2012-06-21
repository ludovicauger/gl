      SUBROUTINE COVKRKT(LDBUG)

!**** *COVKRKT*  - Compute KRKt to update error covariance

!     Purpose.
!     --------
!           run the Kalman filter in pseudo-operational mode

!**   Interface.
!     ----------
!        *CALL* *COVKRKT(LDBUG)

!     Explicit arguments :
!     --------------------
!        input : LDBUG switch for detailed diagnostics

!     Implicit arguments :
!     --------------------
!        input : K.squroot of R lines on disk 'LINKSR'
!        output : KRKt lines on disk 'LINKRK' in spectral space
!        logical units NULUSR2, NULUSR5

!     Method.
!     -------
!        1. Load K(SR) <- LINKSR
!        2. Compute KRKt and convert it -> LINKRK
!        3. Transpose it LINKRK -> COLKRKOI
!        4. Convert it COLKRKOI -> LINKRK

!     Externals.
!     ----------
!        COVOITR to transpose a matrix on disk
!        COVOICV to convert a gridpoint vector into cont.var.space
!        USER_CLOCK

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 92-03-05 Francois Bouttier
!        Modified : 97-10-03 D Dent (replace SECOND with USER_CLOCK)
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDLON
      USE YOMLUN   , ONLY : NULOUT   ,NULUSR2  ,NULUSR5
      USE YOMCVA   , ONLY : NVADIM   ,NOBPAC   ,VBZX

      IMPLICIT LOGICAL(L)

      INTERFACE
#include "user_clock.h"
      END INTERFACE

      INTEGER ILINKSR(NOBPAC),IKSR(NDLON*NDGL,NOBPAC)
      INTEGER IOBTODO(NDLON*NDGL)
      REAL ZOI(NDLON*NDGL)
      REAL ZLINKSR(NOBPAC),ZKSR(NDLON*NDGL,NOBPAC)
      REAL ZEXPL(NDLON*NDGL)
      REAL ZDIAG(NDLON,NDGL)

!*    1. Load K(SR) in memory
!        --------------------

      WRITE(NULOUT,*) '  Reading KSR coeffs'
      CALL USER_CLOCK(PTOTAL_CP=ZTIM1)
      OPEN(NULUSR2,FILE='LINKSR',FORM='UNFORMATTED')
      DO JLIN=1,NDLON*NDGL
        IF(LDBUG.AND.(MOD(JLIN,20).EQ.0))WRITE(NULOUT,*)'  lin ',JLIN
        CALL FLUSH(NULOUT)
        READ(NULUSR2) IOB,ZLINKSR,ILINKSR
        IOBTODO(JLIN)=IOB
        DO JIND=1,NOBPAC
          ZKSR(JLIN,JIND)=ZLINKSR(JIND)
          IKSR(JLIN,JIND)=ILINKSR(JIND)
        ENDDO
      ENDDO
      CLOSE(NULUSR2)
      CALL USER_CLOCK(PTOTAL_CP=ZTIM2)
      IF(LDBUG)WRITE(NULOUT,*) '     time=',ZTIM2-ZTIM1

!*    2. Compute and convert lines of KRKt
!        ---------------------------------

      WRITE(NULOUT,*) '  Sparse product KRKt'
      CALL USER_CLOCK(PTOTAL_CP=ZTIM1)
      OPEN(NULUSR5,FILE='LINKRK',FORM='UNFORMATTED')

!         2.1 Loop on KRKt lines

      DO JLIN=1,NDLON*NDGL
        IF(LDBUG.AND.(MOD(JLIN,20).EQ.0))WRITE(NULOUT,*)'  lin ',JLIN
        CALL FLUSH(NULOUT)

!         2.2 Build an explicit KSR line

        DO JCOL=1,NDLON*NDGL
          ZEXPL(JCOL)=0.
        ENDDO
        DO JIND=1,IOBTODO(JLIN)
          ZEXPL(IKSR(JLIN,JIND))=ZKSR(JLIN,JIND)
        ENDDO

!          2.3 Multiply by sparse KSR matrix to get KRKt line

        DO JCOL=1,NDLON*NDGL
          ZOI(JCOL)=0.
          DO JIND=1,IOBTODO(JCOL)
            ZOI(JCOL)=ZOI(JCOL)+ZEXPL(IKSR(JCOL,JIND))*ZKSR(JCOL,JIND)
          ENDDO
        ENDDO

!          2.4 Write line in control var space & loop

        CALL COVOICV(ZOI,VBZX,.TRUE.)
        WRITE(NULUSR5) VBZX
      ENDDO
      CLOSE(NULUSR5)
      CALL USER_CLOCK(PTOTAL_CP=ZTIM2)
      IF(LDBUG)WRITE(NULOUT,*) '     time=',ZTIM2-ZTIM1

!*    3. Transpose KRKt (cont.var x analysis spaces)
!        -------------------------------------------

      WRITE(NULOUT,*) '  transposition of KRKt'
      CALL USER_CLOCK(PTOTAL_CP=ZTIM1)
      OPEN(NULUSR2,FILE='LINKRK',FORM='UNFORMATTED')
      OPEN(NULUSR5,FILE='COLKRKOI',FORM='UNFORMATTED')
      CALL COVOITR(NULUSR2,NULUSR5,NDLON*NDGL,NVADIM,40)
      CLOSE(NULUSR2)
      CLOSE(NULUSR5)
      CALL USER_CLOCK(PTOTAL_CP=ZTIM2)
      IF(LDBUG)WRITE(NULOUT,*) '     time=',ZTIM2-ZTIM1

!*    4. Convert KRKt in (cont.var x cont.var) space
!        -------------------------------------------

!     In fact we get the transpose of the result
!     but since it is symmetric...
      WRITE(NULOUT,*) '  Spectral tranform of KRKt'
      CALL USER_CLOCK(PTOTAL_CP=ZTIM1)
      OPEN(NULUSR2,FILE='COLKRKOI',FORM='UNFORMATTED')
      OPEN(NULUSR5,FILE='LINKRK',FORM='UNFORMATTED')
      DO JLIN=1,NVADIM
        IF(LDBUG.AND.(MOD(JLIN,20).EQ.0))WRITE(NULOUT,*)'  lin ',JLIN
        CALL FLUSH(NULOUT)
        READ(NULUSR2) ZOI
        CALL COVOICV(ZOI,VBZX,.TRUE.)
        WRITE(NULUSR5) VBZX
      ENDDO
      CLOSE(NULUSR2)
      CLOSE(NULUSR5)
      CALL USER_CLOCK(PTOTAL_CP=ZTIM2)
      IF(LDBUG)WRITE(NULOUT,*) '     time=',ZTIM2-ZTIM1

      RETURN
      END SUBROUTINE COVKRKT
