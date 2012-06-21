      SUBROUTINE SPERAD(PPHYS,PSPEC)

!**** *SPERAD*    - ADJOINT OF SPEREESM = GRIDPOINT TO SPECTRAL
!                   FOR CANONICAL-NORMED SPACES

!     PURPOSE.
!     --------
!        SPECIFY GRADIENT FIELDS

!**   INTERFACE.
!     ----------

!        *CALL* *SPERAD(PPHYS,PSPEC)*

!        INPUT  : PPHYS(NDLON,NDGL) GRIDPOINT GRADIENT
!        OUTPUT : PSPEC(NSPEC2) SPECTRAL GRADIENT

!     METHOD.
!     -------
!        Remember adjoint definition vs. scalar products
!        SPEREESM/REESPESM are unitary vs. L2-norms
!        You have their transpose if you normalize/denormalize by the
!        L2-norm coefficients

!     EXTERNALS.
!     ----------
!        REESPESM

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        F. Bouttier   *CNRM/GMAP*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL 92-06-05.
!        Modified 95-06-06 L.Isaksen   Reordering of spectral arrays
!        Modified : 95-12-22 M.Hamrud    Change of ZPHYS layout
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NDLSM    ,NSMAX    ,NSPEC2
      USE YOMLAP   , ONLY : NASM0
      USE YOMLEG   , ONLY : RW
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NBDYSZ

      IMPLICIT LOGICAL (L)

      REAL PSPEC(NSPEC2),PPHYS(NDLON,NDGL)
      REAL ZSPEC(1,NSPEC2),ZPHYS(NBDYSZ)
      REAL ZSCASP(1,NSPEC2),ZSCAPH(0:NDLSM,1,NDGSA:NDGEN)
!     ------------------------------------------------------------------

!*    1.    INITIALIZE SPECTRAL AND GDPT SCALAR PRODUCTS
!           --------------------------------------------

      DO J1=1,NSPEC2
        ZSCASP(1,J1)=2.
      ENDDO
      DO J1=0,NSMAX
        ZSCASP(1,NASM0(0)+J1*2)=1.
      ENDDO
      DO JGL=1,NDGL
        DO JLON=1,NLOEN(JGL)
          ZSCAPH(JLON,1,JGL)=1./REAL(NLOEN(JGL))*RW(JGL)
        ENDDO
      ENDDO

!*    2.     ADJOINT OF SPEREESM
!            -------------------
      DO JLAT=1,NDGL
        DO JLON=1,NDLON
          ZPHYS(JLON+NSTAGP(JLAT))=PPHYS(JLON,JLAT)/ZSCAPH(JLON,1,JLAT)
        ENDDO
      ENDDO
      CALL REESPESM(1,1,ZSPEC,ZPHYS)
      DO J1=1,NSPEC2
        PSPEC(J1)=ZSPEC(1,J1)*ZSCASP(1,J1)
      ENDDO

      RETURN
      END SUBROUTINE SPERAD
