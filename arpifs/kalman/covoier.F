      SUBROUTINE COVOIER

!**** *COVOIER*  - Update error covariances using suboptimal gain

!     Purpose.
!     --------
!           run the Kalman filter in pseudo-operational mode

!**   Interface.
!     ----------
!        *CALL* *COVOIER

!     Explicit arguments :
!     --------------------
!        None.

!     Implicit arguments :
!     --------------------
!        input : observation file with active obs marked as FLG=0
!                K and KH lines on disk 'LINK', 'LINKH'
!                RCOVK forecast error covariances
!                LOIER debugging switch
!        output : RCOVK updated according to K

!     Method.
!     -------
!        1. Convert KH into control variable space
!             1.1 Transpose it LINKH -> COLKHOI
!             1.2 Convert it COLKHOI -> COLKHCV
!             1.2 Transpose it COVKHCV -> LINKH
!        2. Compute (I-KH)P(I-KH)t in subroutine COVKPKT
!        3. Compute KRKt in subroutine COVKRKT
!        4. Compute Pa=(I-KH)P(I-KH)t+KRKt into RCOVK

!     Externals.
!     ----------
!        COVOITR to transpose a matrix on disk
!        COVKPKT to compute (I-KH)P(I-KH)t economically
!        COVKRKT to compute KRKT economically
!        USER_CLOCK

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 92-01-19 Francois Bouttier
!        Modified : 97-10-03 D Dent (replace SECOND with USER_CLOCK)
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDLON
      USE YOMLUN   , ONLY : NULOUT   ,NULUSR2  ,NULUSR5
      USE YOMCVA   , ONLY : NVADIM   ,VBZX     ,RCOVK
      USE YOMKAL   , ONLY : LOIER

      IMPLICIT LOGICAL(L)

      INTERFACE
#include "user_clock.h"
      END INTERFACE

      REAL ZOI(NDLON*NDGL)

!*    1. Convert KH into control variable space

      CALL USER_CLOCK(PTOTAL_CP=ZINIT)
      WRITE(NULOUT,*) 'Update of the analysis error matrix'
      WRITE(NULOUT,*) '1. Preparing KH'

!        1.1 Transposition

      WRITE(NULOUT,*) '  Transposition of KH matrix'
      CALL FLUSH(NULOUT)
      OPEN(NULUSR2,FILE='LINKH',FORM='UNFORMATTED')
      OPEN(NULUSR5,FILE='COLKHOI',FORM='UNFORMATTED')
      CALL COVOITR(NULUSR2,NULUSR5,NDLON*NDGL,NVADIM,40)
      CLOSE(NULUSR2)
      CLOSE(NULUSR5)
      CALL USER_CLOCK(PTOTAL_CP=ZTIM)
      WRITE(NULOUT,*) '     time=',ZTIM-ZINIT
      ZINIT=ZTIM

!        1.2 Conversion

      WRITE(NULOUT,*) '  Spectral transform of KH columns'
      OPEN(NULUSR2,FILE='COLKHOI',FORM='UNFORMATTED')
      OPEN(NULUSR5,FILE='COLKHCV',FORM='UNFORMATTED')
      DO JCOL=1,NVADIM
        IF(LOIER.AND.(MOD(JCOL,20).EQ.0))THEN
          WRITE(NULOUT,*)'  col ',JCOL
          CALL FLUSH(NULOUT)
        ENDIF
        READ(NULUSR2) ZOI
        CALL COVOICV(ZOI,VBZX,.TRUE.)
        WRITE(NULUSR5) VBZX
      ENDDO
      CLOSE(NULUSR2)
      CLOSE(NULUSR5)
      CALL USER_CLOCK(PTOTAL_CP=ZTIM)
      WRITE(NULOUT,*) '     time=',ZTIM-ZINIT
      ZINIT=ZTIM

!         1.3 Transposition

      WRITE(NULOUT,*) '  Transposition of KH matrix'
      CALL FLUSH(NULOUT)
      OPEN(NULUSR2,FILE='COLKHCV',FORM='UNFORMATTED')
      OPEN(NULUSR5,FILE='LINKH',FORM='UNFORMATTED')
      CALL COVOITR(NULUSR2,NULUSR5,NVADIM,NVADIM,40)
      CLOSE(NULUSR2)
      CLOSE(NULUSR5)
      CALL USER_CLOCK(PTOTAL_CP=ZTIM)
      WRITE(NULOUT,*) '     time=',ZTIM-ZINIT
      ZINIT=ZTIM
!cccccccccc debugger's advice ccccccccccccccccccccccccccccccccc
!cc     To check H operator in z500 space :
!cc    1 gdpt basis vector -> covoicv -> mult by one LINH line
!cc    check the resulting obs increment
!cc     To check H lines in z500 space :
!cc    read one LINH line
!cc    -> baladin (or bounded g/f) -> adjoint of reespe
!cc    yields 1 line of H = adjoint z500 field
!cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!cc     To check KH columns : they are proportional to K cols
!cc    1 gdpt basis vector -> covoicv -> matrix mult by LINKH
!cc    -> balad -> speree -> yields one z500/z500 field
!cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

!*    2. Compute (I-KH)P(I-KH)t inside RCOVK
!        -----------------------------------

      WRITE(NULOUT,*) '2. Computing (I-KH)P(I-KH)t'
      CALL COVKPKT(LOIER)
!cccccccccc debugger's advice ccccccccccccccccccccccccccccccccc
!cc     To see KHPHKt or (I-KH)P(I-KH)t lins, cols & diag :
!cc   multiply lines & cols by rlapin -> covspre
!cc   -> multiply by f1.f2/g2
!cc   yields z2 covariance & variance fields
!cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

!*    3. Compute KRKt on disk
!        --------------------

      WRITE(NULOUT,*) '3. Computing KRKt'
      CALL COVKRKT(LOIER)

!*    4. Compute (I-KH)P(I-KH)t+KRKt
!        ---------------------------

      WRITE(NULOUT,*) '4. Computing (I-KH)P(I-KH)t+KRKt'
      OPEN(NULUSR2,FILE='LINKRK',FORM='UNFORMATTED')
      DO JLIN=1,NVADIM
        IF(LOIER.AND.(MOD(JLIN,20).EQ.0))THEN
          WRITE(NULOUT,*)'  lin ',JLIN
          CALL FLUSH(NULOUT)
        ENDIF
        READ(NULUSR2) VBZX
        DO JCOL=1,NVADIM
          RCOVK(JLIN,JCOL)=RCOVK(JLIN,JCOL)+VBZX(JCOL)
        ENDDO
      ENDDO
      CLOSE(NULUSR2)
      CALL USER_CLOCK(PTOTAL_CP=ZTIM)
      WRITE(NULOUT,*) '     time=',ZTIM-ZINIT
      ZINIT=ZTIM

      RETURN
      END SUBROUTINE COVOIER
