      SUBROUTINE COVDBG

!**** *COVDBG*  - Various diagnostics on the Kalman filter

!     Purpose.
!     --------
!           Debug the EKF

!**   Interface.
!     ----------
!        *CALL* *COVDBG

!     Explicit arguments :
!     --------------------
!        None

!     Implicit arguments :
!     --------------------
!        RCOVK covariance matrix
!        VBZG state of the model

!     Method.
!     -------
!        1. print VBZG : spectral,gdptxvorticity,geopotential perturb
!        2. print RCOVK : spectral coeffs, standard height error field
!        3. check positive definiteness of RCOVK: Schwartz inequality

!     Externals.
!     ----------
!        COVPRT,COVSIGZ

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 92-09-12 Francois Bouttier
!        Modified 95-06-06 by L.Isaksen : Reordering of spectral arrays
!        Modified : 95-12-22 M.Hamrud    Change of ZPHYS layout
!        Modified : 98-03-17  R. El Khatib    SPREORD
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - removal of argument .FALSE. in 'CALL SPEREESM'.
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NSMAX    ,NSPEC2
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCVA   , ONLY : NVADIM   ,VBZG     ,RCOVK
      USE YOMLAP   , ONLY : NASN0
      USE YOMGEM   , ONLY : NSTAGP   ,NBDYSZ
      USE YOMCAIN  , ONLY : CAIN

      IMPLICIT LOGICAL(L)
      REAL ZPHYS(NBDYSZ),ZCHA(NDLON,NDGL)
      REAL ZVBZG(NSPEC2)

!*    1. Check Model state
!        -----------------

      WRITE(NULOUT,*) '-------------------------------'
      WRITE(NULOUT,*) 'DETAILED DIAGNOSTICS OF THE EKF'
      WRITE(NULOUT,*) '-------------------------------'
      WRITE(NULOUT,*) ' '
      WRITE(NULOUT,*) '  1. MODEL STATE'

!      1.1 Spectral components

      WRITE(NULOUT,*) 'SPECTRAL VORTICITY:'
      WRITE(NULOUT,*) '  N=0 :  ',VBZG(NASN0(0))
      DO JN=1,NSMAX
        WRITE(NULOUT,*) '  N=',JN,' :   M<0:'
        WRITE(NULOUT,112) (VBZG(NASN0(JN)+JM),JM=-JN,-1)
        WRITE(NULOUT,113) VBZG(NASN0(JN))
        WRITE(NULOUT,112) (VBZG(NASN0(JN)+JM),JM=1,JN)
      ENDDO
112   FORMAT(8(1X,E8.2))
113   FORMAT(' M=0: ',E8.2,'    M>0:')

!      1.2 Spectrum

      WRITE(NULOUT,*) 'SPECTRUM :'
      CALL CAIN (VBZG)
      CALL SPNORM(0)

!      1.3 Gridpoint field

      WRITE(NULOUT,*) 'GRIDPOINT VALUES :'
      CALL SPREORD(1,VBZG,ZVBZG,.TRUE.)
      CALL SPEREESM(1,1,ZVBZG,ZPHYS)
      DO JGL=1,NDGL
        WRITE(NULOUT,132) JGL,(ZPHYS(JJ+NSTAGP(JGL)),JJ=1,8)
132     FORMAT(1X,I3,':',8(1X,E8.2))
      ENDDO

!*    2. Check Matrix
!        ------------

      WRITE(NULOUT,*)
      WRITE(NULOUT,*) ' 2. MATRIX RCOVK :'
      WRITE(NULOUT,*) ' '

!      2.1 Spectral coefficients of the vorticity covariances

      WRITE(NULOUT,*) ' SPECTRAL MATRIX '
      WRITE(NULOUT,*) ' '
      CALL COVPRT

!      2.2 Gridpoint field of the diagonal, in height space

      WRITE(NULOUT,*)'DIAGONAL OF THE MATRIX: HEIGHT STD. ERROR FIELD'
      WRITE(NULOUT,*)' Starting COVSIGZ...'
      CALL COVSIGZ(ZCHA)
      WRITE(NULOUT,*)' ...end of COVSIGZ.'
      WRITE(NULOUT,*)'PART OF THE HEIGHT STDERR GDPT FIELD:'
      DO JGL=1,NDGL
        WRITE(NULOUT,222) JGL,(ZCHA(JJ,JGL),JJ=1,8)
222     FORMAT(1X,I3,':',(1X,8E8.2))
      ENDDO

      RETURN
      END SUBROUTINE COVDBG
