      SUBROUTINE COVGACO

!**** *COVGACO*  - Update covariances with the gain equation

!     Purpose.
!     --------
!           Kalman pseudo-assimilation with OI gdpt gain matrices

!**   Interface.
!     ----------
!        *CALL* *COVGACO

!     Explicit arguments :
!     --------------------
!        None

!     Implicit arguments :
!     --------------------
!        input : OI gain files LINKHhh,LINKSRhh (see COVANOI)
!        input/output : RCOVK covariance matrix

!     Method.
!     -------
!        1. Build filenames according to the analysis time
!           and copy the files into LINKH,LINKSR
!        2. Update the covariances like COVOIER without
!           LINKH spectral conversion :
!            2.1. Compute (I-KH)P(I-KH)t in subroutine COVKPKT
!            2.2. Compute KRKt in subroutine COVKRKT
!            2.3. Compute Pa=(I-KH)P(I-KH)t+KRKt into RCOVK

!     Externals.
!     ----------
!        COVKPKT,COVKRKT
!        USER_CLOCK

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 93-03-24 Francois Bouttier
!        Modified : 97-10-03 D Dent (replace SECOND with USER_CLOCK)
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDLON
      USE YOMLUN   , ONLY : NULOUT   ,NULUSR2  ,NULUSR5
      USE YOMCVA   , ONLY : NVADIM   ,NOBPAC   ,VBZX     ,RCOVK
      USE YOMKAL   , ONLY : NKALTIM

      IMPLICIT LOGICAL(L)

      INTERFACE
#include "user_clock.h"
      END INTERFACE

      CHARACTER CLINKH*16,CLINKSR*16
      REAL ZBUFKH(NVADIM),ZBUFKSR(NOBPAC)
      INTEGER IBUFKSR(NOBPAC)

!*    1. File initializations
!        --------------------

      LLBUG=.FALSE.
      CALL USER_CLOCK(PTOTAL_CP=ZINIT)

!       1.1. Build input filenames

      CLINKH='LINKH'
      CLINKSR='LINKSR'
      WRITE(CLINKH(6:8),'(I3.3)') NKALTIM
      WRITE(CLINKSR(7:9),'(I3.3)') NKALTIM
      WRITE(NULOUT,*) ' Fetching gain data from files : ',
     &   CLINKH,' and ',CLINKSR
      CALL FLUSH(NULOUT)

!       1.2.  Copy the files

      IF(CLINKH.NE.'LINKH') THEN
        WRITE(NULOUT,*) 'Copying file ',CLINKH,' to LINKH...'
        OPEN(NULUSR2,FILE=CLINKH,FORM='UNFORMATTED')
        OPEN(NULUSR5,FILE='LINKH',FORM='UNFORMATTED')
        DO JJ=1,NVADIM
          READ(NULUSR2) ZBUFKH
          WRITE(NULUSR5) ZBUFKH
        ENDDO
        CLOSE(NULUSR2)
        CLOSE(NULUSR5)
      ENDIF
      IF(CLINKSR.NE.'LINKSR') THEN
        WRITE(NULOUT,*) 'Copying file ',CLINKSR,' to LINKSR...'
        OPEN(NULUSR2,FILE=CLINKSR,FORM='UNFORMATTED')
        OPEN(NULUSR5,FILE='LINKSR',FORM='UNFORMATTED')
        DO JJ=1,NDLON*NDGL
          READ(NULUSR2) IBUF,ZBUFKSR,IBUFKSR
          WRITE(NULUSR5) IBUF,ZBUFKSR,IBUFKSR
        ENDDO
        CLOSE(NULUSR2)
        CLOSE(NULUSR5)
      ENDIF
      CALL USER_CLOCK(PTOTAL_CP=ZTIM)
      WRITE(NULOUT,*) '       time=',ZTIM-ZINIT

!*    2. Update error covariances using that gain matrix
!        -----------------------------------------------


!       2.1. Compute (I-KH)P(I-KH)t inside RCOVK

      WRITE(NULOUT,*) '  2.1 Computing (I-KH)P(I-KH)t'
      CALL COVKPKT(LLBUG)
      CALL USER_CLOCK(PTOTAL_CP=ZTIM)
      WRITE(NULOUT,*) '     time=',ZTIM-ZINIT
!cccccccccc debugger's advice ccccccccccccccccccccccccccccccccc
!cc     To see KHPHKt or (I-KH)P(I-KH)t lins, cols & diag :
!cc   multiply lines & cols by rlapin -> covspre
!cc   -> multiply by f1.f2/g2
!cc   yields z2 covariance & variance fields
!cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

!       2.2. Compute KRKt on disk

      WRITE(NULOUT,*) '  2.2 Computing KRKt'
      CALL COVKRKT(LLBUG)
      CALL USER_CLOCK(PTOTAL_CP=ZTIM)
      WRITE(NULOUT,*) '     time=',ZTIM-ZINIT

!       2.3. Compute (I-KH)P(I-KH)t+KRKt

      WRITE(NULOUT,*) '  2.3 Computing (I-KH)P(I-KH)t+KRKt'
      OPEN(NULUSR2,FILE='LINKRK',FORM='UNFORMATTED')
      DO JLIN=1,NVADIM
        IF(LLBUG.AND.(MOD(JLIN,20).EQ.0))WRITE(NULOUT,*)'  lin ',JLIN
        CALL FLUSH(NULOUT)
        READ(NULUSR2) VBZX
        DO JCOL=1,NVADIM
          RCOVK(JLIN,JCOL)=RCOVK(JLIN,JCOL)+VBZX(JCOL)
        ENDDO
      ENDDO
      CLOSE(NULUSR2)

      CALL USER_CLOCK(PTOTAL_CP=ZTIM)
      WRITE(NULOUT,*) 'CPU Time for covariance update :',ZTIM-ZINIT
      RETURN
      END SUBROUTINE COVGACO
