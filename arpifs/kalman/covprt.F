      SUBROUTINE COVPRT

!**** *COVPRT*  - PRINT OF THE COVARIANCES MATRIX


!     Purpose.
!     --------
!           PRINT OF THE COVARIANCES MATRIX

!**   Interface.
!     ----------
!        *CALL* *COVPRT

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        RCOVK input
!        NULOUT output unit (ascii)

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        ECMWF research department documentation of the
!     "in core model"

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        Modified   92-09-12 F.Bouttier rename PRTCOV and diagonal output
!-----------------------------------------------------------------------

      USE YOMDIM   , ONLY : NSMAX
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCVA   , ONLY : NVADIM   ,VBZX     ,RCOVK
      USE YOMLAP   , ONLY : NASN0
      USE YOMCAIN  , ONLY : CAIN

      IMPLICIT LOGICAL(L)
!      -----------------------------------------------------------

!*       1.    Print the superior 12-12 bloc of RCOVK.
!              ---------------------------------------

      WRITE(NULOUT,*)'  '

      WRITE(NULOUT,*)' BLOC 14-7'
      DO JI=1,14
        WRITE(NULOUT,111)JI,(RCOVK(JI,J),J=1,7)
      ENDDO
111   FORMAT(1X,I2,7(1X,E9.3))

!*       2.    Print the diagonal RCOVK.
!              -------------------------

      WRITE(NULOUT,*) '-----------------------------------'
      WRITE(NULOUT,*) 'SPECTRAL COMPONENTS OF THE DIAGONAL'
      WRITE(NULOUT,*) '-----------------------------------'
      WRITE(NULOUT,*) '  N=0  :',RCOVK(NASN0(0),NASN0(0))
      DO JN=1,NSMAX
        WRITE(NULOUT,*) '  N=',JN,' : M<0:'
        WRITE(NULOUT,212)
     &   (RCOVK(NASN0(JN)+JM,NASN0(JN)+JM),JM=-JN,-1)
        WRITE(NULOUT,213) RCOVK(NASN0(JN),NASN0(JN))
        WRITE(NULOUT,212)
     &   (RCOVK(NASN0(JN)+JM,NASN0(JN)+JM),JM=1,JN)
      ENDDO
212   FORMAT(8(1X,E8.2))
213   FORMAT(' M=0: ',E8.2,'    M>0:')
      WRITE(NULOUT,*) ' '

!*        3.    Spectrum of the diagonal.
!               -------------------------

      DO JJ=1,NVADIM
        VBZX(JJ)=RCOVK(JJ,JJ)
      ENDDO
      WRITE(NULOUT,*) '-----------------------------------'
      WRITE(NULOUT,*) 'SPECTRUM OF THE DIAGONAL OF RCOVK :'
      WRITE(NULOUT,*) '-----------------------------------'
      CALL CAIN (VBZX)
      CALL SPNORM(0)
      WRITE(NULOUT,*) ' '

      RETURN
      END SUBROUTINE COVPRT
