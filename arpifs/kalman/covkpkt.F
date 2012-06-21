      SUBROUTINE COVKPKT(LDBUG)

!**** *COVKPKT*  - Compute (I-KH)P(I-KH)t to update error covariances

!     Purpose.
!     --------
!           run the Kalman filter in pseudo-operational mode

!**   Interface.
!     ----------
!        *CALL* *COVKPKT(LDBUG)

!     Explicit arguments :
!     --------------------
!        input : LDBUG logical switch for detailed diagnostics

!     Implicit arguments :
!     --------------------
!        input  : KH lines on disk 'LINKH'
!                 RCOVK forecast error covariances
!        output : RCOVK updated according to KH
!        logical units : NULUSR2, NULUSR5

!     Method.
!     -------
!        1. Compute KHP : LINKH.RCOVK -> LINKHP file
!        2. Subtract KHP from RCOVK <- LINKHP file
!        3. Compute KHP(I-KH)t:LINKH.RCOVKt->LINKHPIKH file
!        4. Subtract KHP(I-KH)t from RCOVK

!     Externals.
!     ----------
!        COVOITR to transpose a matrix on disk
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

      USE YOMLUN   , ONLY : NULOUT   ,NULUSR2  ,NULUSR5
      USE YOMCVA   , ONLY : NVADIM   ,VBZX     ,RCOVK

      IMPLICIT LOGICAL(L)

      INTERFACE
#include "user_clock.h"
      END INTERFACE

      REAL ZBUF(NVADIM)

!*    1. Compute KHP line by line
!        ------------------------

      CALL USER_CLOCK(PTOTAL_CP=ZTIM1)
      WRITE(NULOUT,*) '  Product KHP'
      OPEN(NULUSR2,FILE='LINKH',FORM='UNFORMATTED')
      OPEN(NULUSR5,FILE='LINKHP',FORM='UNFORMATTED')
      DO JLIN=1,NVADIM
        IF(LDBUG.AND.(MOD(JLIN,20).EQ.0))WRITE(NULOUT,*)'  lin ',JLIN
        CALL FLUSH(NULOUT)
        READ(NULUSR2) VBZX
!       line.RCOVK = RCOVKt.column
        CALL MXVA(RCOVK,NVADIM,1,VBZX,1,ZBUF,1,NVADIM,NVADIM)
        WRITE(NULUSR5) ZBUF
      ENDDO
      CLOSE(NULUSR2)
      CLOSE(NULUSR5)
      CALL USER_CLOCK(PTOTAL_CP=ZTIM2)
      WRITE(NULOUT,*) '     time=',ZTIM2-ZTIM1

!*    2. Subtract from RCOVK to get (I-KH)P
!        ----------------------------------

      WRITE(NULOUT,*) '  (I-KH)P subtraction'
      CALL USER_CLOCK(PTOTAL_CP=ZTIM1)
      OPEN(NULUSR2,FILE='LINKHP',FORM='UNFORMATTED')
      DO JLIN=1,NVADIM
        IF(LDBUG.AND.(MOD(JLIN,20).EQ.0))WRITE(NULOUT,*)'  lin ',JLIN
        CALL FLUSH(NULOUT)
        READ(NULUSR2) VBZX
        DO JCOL=1,NVADIM
          RCOVK(JLIN,JCOL)=RCOVK(JLIN,JCOL)-VBZX(JCOL)
        ENDDO
      ENDDO
      CLOSE(NULUSR2)
      CALL USER_CLOCK(PTOTAL_CP=ZTIM2)
      WRITE(NULOUT,*) '     time=',ZTIM2-ZTIM1
!ccccccccdebugger's adviceccccccccccccccccccccccccccccccccccccccc
!cc      To check (I-KH)P or KHP lines & columns & diag :
!cc   mult RCOVK by RLAPIN -> COVSPRE -> extract lines,cols,diag
!cc   -> mult by f1.f2/g2 to get (z,z) covariances
!cc      Looking at KHP is nice because, roughly speaking
!cc           (I-KH)P(I-KH)t = P - ''2.KHP'' + O(K)
!cc      There must be a problem if (KHP)ii <0 !
!cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

!*    3. Compute KHP(I-KH)t line by line
!        -------------------------------

      WRITE(NULOUT,*) ' product KHP(I-KH)t'
      CALL USER_CLOCK(PTOTAL_CP=ZTIM1)
      OPEN(NULUSR2,FILE='LINKH',FORM='UNFORMATTED')
      OPEN(NULUSR5,FILE='LINKHPIKH',FORM='UNFORMATTED')
      DO JLIN=1,NVADIM
        IF(LDBUG.AND.(MOD(JLIN,20).EQ.0))WRITE(NULOUT,*)'  lin ',JLIN
        CALL FLUSH(NULOUT)
        READ(NULUSR2) VBZX
!       columns= RCOVK.columns
        CALL MXVA(RCOVK,1,NVADIM,VBZX,1,ZBUF,1,NVADIM,NVADIM)
        WRITE(NULUSR5) ZBUF
      ENDDO
      CLOSE(NULUSR2)
      CLOSE(NULUSR5)
      CALL USER_CLOCK(PTOTAL_CP=ZTIM2)
      WRITE(NULOUT,*) '     time=',ZTIM2-ZTIM1

!*    4. Subtract from RCOVKt to get (I-KH)P(I-KH)t
!        ------------------------------------------

!      in fact we get the transpose of the result, but
!      since it is symmetric...
      WRITE(NULOUT,*)'  Subtraction (I-KH)P(I-KH)t'
      CALL USER_CLOCK(PTOTAL_CP=ZTIM1)
      OPEN(NULUSR2,FILE='LINKHPIKH',FORM='UNFORMATTED')
      DO JLIN=1,NVADIM
        IF(LDBUG.AND.(MOD(JLIN,20).EQ.0))WRITE(NULOUT,*)'  lin ',JLIN
        CALL FLUSH(NULOUT)
        READ(NULUSR2) VBZX
        DO JCOL=1,NVADIM
          RCOVK(JCOL,JLIN)=RCOVK(JCOL,JLIN)-VBZX(JCOL)
        ENDDO
      ENDDO
      CLOSE(NULUSR2)
      CALL USER_CLOCK(PTOTAL_CP=ZTIM2)
      WRITE(NULOUT,*) '     time=',ZTIM2-ZTIM1
!ccccccccdebugger's adviceccccccccccccccccccccccccccccccccccccccc
!cc      To check (I-KH)P(I-KH)t or KHPHKt lines & columns & diag :
!cc   mult RCOVK by RLAPIN -> COVSPRE -> extract lines,cols,diag
!cc   -> mult by f1.f2/g2 to get (z,z) covariances
!cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      RETURN
      END SUBROUTINE COVKPKT
