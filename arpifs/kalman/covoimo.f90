      SUBROUTINE COVOIMO(PINCREM)

!**** *COVOIMO*  - Update the model state with gdpt increments

!     Purpose.
!     --------
!           Kalman assimilation with pseudo-operational OI algorithm

!**   Interface.
!     ----------
!        *CALL* *COVOIMO(PINCREM)

!     Explicit arguments :
!     --------------------
!        Input : PINCREM(NDLON*NDGL) raw increment field

!     Implicit arguments :
!     --------------------
!        Analysis/Control variable relationship in COVOICV
!        Debugging switch LOIMO

!     Method.
!     -------
!        1. Optionally write the gdpt increment field
!        2. Filter it in control variable space
!        3. Add it to first-guess X state in VBZG

!     Externals.
!     ----------
!        COVOICV, COVOUT, BALADS, SPEREESM

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 93-01-04 Francois Bouttier
!        Modified 94-09-06 F. Bouttier   update interface with BALAD
!        Modified 95-06-06 L.Isaksen     Reordering of spectral arrays
!        Modified 95-12-22 M.Hamrud      Change of ZGDPT layout
!        Modified 95-10-12 F. Veerse     Add an argument to BALADS interface
!        Modified 96-04-04 L.Isaksen     Add an argument to BALADS interface
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - removal of argument .FALSE. in 'CALL SPEREESM'.
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NSMAX    ,NSPEC2   ,NUMP
      USE YOMLUN   , ONLY : NULUSR3
      USE YOMGEM   , ONLY : NSTAGP   ,NBDYSZ
      USE YOMCVA   , ONLY : NVAFRE   ,NVADIM   ,VBZX     ,VBZG
      USE YOMCST   , ONLY : RG
      USE YOMLAP   , ONLY : NASM0    ,NSPINDX
      USE YOMKAL   , ONLY : LOIMO

      IMPLICIT LOGICAL(L)
      REAL PINCREM(NDLON*NDGL),ZCHAINC(NDLON,NDGL)
      REAL ZGDPT(NBDYSZ),ZPHI(NSPEC2),ZVBZX(NSPEC2)

!*    1. Write the gdpt increment field
!        ------------------------------

      IDIMANA=NDLON*NDGL
!        Optional increment writeout before spectral space
      IF(LOIMO) THEN
        ZSUM=0.
        DO JJ=1,IDIMANA
          ZSUM=ZSUM+PINCREM(JJ)
        ENDDO
        ZMOY=ZSUM/REAL(IDIMANA)
        DO JLON=1,NDLON
          DO JGL=1,NDGL
            ZCHAINC(JLON,JGL)=PINCREM((JLON-1)*NDGL+JGL)-ZMOY
          ENDDO
        ENDDO
        CALL COVOUT(NULUSR3,'Increments on z500 mean 0  ',9999,ZCHAINC)
      ENDIF

!*    2. Filter the increment in control variable space
!        ----------------------------------------------

      CALL COVOICV(PINCREM,VBZX,.TRUE.)

!        Optional increment writeout after spectral space
      IF(LOIMO) THEN

!*      1.1 Rearrange from spectral control variable form to state variable form
!           --------------------------------------------------------------------

        DO JSP=1,NVAFRE
          ZVBZX(NSPINDX(JSP))=VBZX(JSP)
        ENDDO
        CALL BALADS(.FALSE.,1./RG,1,1,NUMP,
     &              NSMAX,NASM0,NSPEC2,ZVBZX,ZPHI)
        CALL SPEREESM(1,1,ZPHI,ZGDPT)
        DO JLON=1,NDLON
          DO JGL=1,NDGL
            ZCHAINC(JLON,JGL)=ZGDPT(JLON+NSTAGP(JGL))
          ENDDO
        ENDDO
        CALL COVOUT(NULUSR3,'Filtered increments        ',9999,ZCHAINC)
      ENDIF

!*    3. Add the increment to first-guess X state in VBZG
!        ------------------------------------------------

      DO JS=1,NVADIM
        VBZG(JS)=VBZG(JS)+VBZX(JS)
      ENDDO

      RETURN
      END SUBROUTINE COVOIMO
