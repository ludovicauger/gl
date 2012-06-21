      SUBROUTINE FLTLBALAD


      USE YOMDIM   , ONLY : NFLEVL   ,NFLSUR   ,NSMAX    ,NSPEC2   ,
     &            NCMAX    ,NCPEC2   ,NTMAX    ,NTPEC2   ,NUMP     ,
     &            NUMCP    ,NMSMAX
      USE YOMCT0   , ONLY : LMESSP   ,LELAM
      USE YOMGEM   , ONLY : RLOCEN
      USE YOMLUN   , ONLY : NULOUT   ,NULDILA  ,NULROTC
      USE YOMLAP   , ONLY : NASM0    ,NACM0    ,NATM0    ,NVALUE   ,
     &            NSTREL   ,MYMS     ,RLAPIN   ,RCAPDI
      USE YEMLAP   , ONLY : NESM0
      USE YOMJG    , ONLY : NGEOBAL
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPSP
      USE YOMMP    , ONLY : MYSETA   ,NPROCM

#ifdef DOC

!**** *FLTLBAL*  - PROJECTION on Rossby modes defined by linear balance
!                  equation
!     Purpose.
!     --------
!                 Filtering of fields.

!**   Interface.
!     ----------
!        *CALL* *FLTLBAL

!     Explicit arguments :  NONE
!     --------------------

!     Implicit arguments :
!     --------------------
!      Input/output : spectral arrays SPVOR,SPDIV,SPT and SPSP
!      Input : NGEOBAL geometry option - see YOMJG

!     Method.
!     -------
!        Reset SPDIV and SPSP to zero. Ensure mean SPVOR is zero.
!        Compute SPT as the geopotential (m2.s-2) in geostrophic balance
!      with SPVOR on Beta-plane - see BALAD for details.
!        If there is stretching SPT is computed to have balance on the
!      geographical sphere.
!        The mean geopotential is kept constant through the filtering.

!     Externals.
!     ----------
!        BALAD Put into SPT a geopot. in geostrophic balance with SPVOR

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-08-18
!        Modified :
!     94-09-05  F.Bouttier       interface with BALAD and stretched case
!     95-01-20  M.Fisher         remove hardwiring of NGEOBAL=2
!     95-06-06  L.Isaksen        reordering of spectral arrays
!     95-10-12  F.Veerse         add an argument to BALADS interface
!     96-02-02  L.Isaksen        Adapted for Message Passing
!     96-04-04  L.Isaksen        add an argument to BALADS interface
!     97-05-14  S. Issara        3DVAR ALADIN
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
      REAL ZMEAN(NFLEVL)
      REAL ZTVOR(NFLEVL,NTPEC2),ZCVOR(NFLEVL,NCPEC2)
      REAL ZTT(NFLEVL,NTPEC2),ZCT(NFLEVL,NCPEC2)

!     6. Restore the SPT mean.
!        ---------------------

      IF (MYSETA.EQ.NPROCM(0)) THEN
        DO JLEV=1,NFLEVL
!         ZMEAN does not exist before this line
          IF (LELAM) THEN
            ZMEAN(JLEV)=SPT(JLEV,NESM0(0))
          ELSE
            ZMEAN(JLEV)=SPT(JLEV,NASM0(0))
          ENDIF
!         Here SPT mean comes back into the control variable.
          IF (LELAM) THEN
            SPT(JLEV,NESM0(0))=0.
          ELSE 
            SPT(JLEV,NASM0(0))=0.
          ENDIF
        ENDDO
      ENDIF

!     3. Spectral balance on work sphere.
!        --------------------------------

      IF(NGEOBAL.EQ.1)THEN
!           SPVOR does exist before this line -> additive BALAD
        IF (LELAM) THEN
          CALL EBALADS(.TRUE.,1.,NFLEVL,NFLSUR,NUMP,
     &                NMSMAX,NESM0,NSPEC2,SPT,SPVOR)
        ELSE        
          CALL BALADS(.TRUE.,1.,NFLEVL,NFLSUR,NUMP,
     &              NSMAX,NASM0,NSPEC2,SPT,SPVOR)
        ENDIF
!           Overwrite SPT with BAL(VOR)
        SPT(:,:)=0.

!     4. Spectral balance on geographical sphere using TRAGEO.
!        -----------------------------------------------------

      ELSEIF(NGEOBAL.EQ.2)THEN

!            4.3   Overwrite SPT with BAL(VOR) on work sphere

!          ZTT does not exist before this line
        ZTT(:,:)=0.
        DO JLEV=1,NFLEVL
          DO JNM=1,NSPEC2
            ZTT(JLEV,NSTREL(JNM))=SPT(JLEV,JNM)
            SPT(JLEV,JNM)=0.
          ENDDO
        ENDDO
!           ZCT does not exist before this line
        ZCT(:,:)=0.
        CALL TRAGEOAD(NULROTC,.FALSE.,NULDILA,.FALSE.,NULOUT,LMESSP,
     &                NFLEVL,NFLSUR,
     &                NTMAX,NATM0,NTPEC2,NUMCP,MYMS,NCMAX,NACM0,NCPEC2,
     &                1,1,-1,RLOCEN,0.,ZTT,ZCT)

!            4.2   Balance on geographical sphere

!         ZCVOR does not exist before this line -> non-additive BALAD
!             (to save TRAGEOAD calls)
        CALL BALADS(.FALSE.,1.,NFLEVL,NFLEVL,NUMP,
     &              NCMAX,NACM0,NCPEC2,ZCT,ZCVOR)

!            4.1. Compute vorticity on geographical sphere
!                 using transform on streamfunction

        DO JLEV=1,NFLEVL
          DO JNM=1,NCPEC2
            ZCVOR(JLEV,JNM)=ZCVOR(JLEV,JNM)*RCAPDI(NVALUE(JNM))
          ENDDO
        ENDDO
!         ZTVOR does not exist before this line
        ZTVOR(:,:)=0.
        CALL TRAGEOAD(NULROTC,.FALSE.,NULDILA,.FALSE.,NULOUT,LMESSP,
     &                NFLEVL,NFLSUR,
     &                NTMAX,NATM0,NTPEC2,NUMCP,MYMS,NCMAX,NACM0,NCPEC2,
     &                1,1,1,RLOCEN,0.,ZTVOR,ZCVOR)
        DO JLEV=1,NFLEVL
          DO JNM=1,NSPEC2
            SPVOR(JLEV,JNM)=SPVOR(JLEV,JNM)+ZTVOR(JLEV,NSTREL(JNM))*
     &         RLAPIN(NVALUE(JNM))
          ENDDO
        ENDDO
!       ZTVOR does not exist after this line

!     5. Spectral geographical balance directly on work sphere.
!        ------------------------------------------------------

      ELSEIF(NGEOBAL.EQ.3)THEN
        CALL ABOR1('NGEOBAL=3 IS NOT IMPLEMENTED')
      ENDIF

!     2.   Security on mean vorticity, save SPT mean.
!          ------------------------------------------

      IF (MYSETA.EQ.NPROCM(0)) THEN
        DO JLEV=1,NFLEVL
          IF (LELAM) THEN
            SPVOR(JLEV,NESM0(0)) = 0.
          ELSE 
            SPVOR(JLEV,NASM0(0)) = 0.
          ENDIF
!       Here SPT mean is temporarily removed from the control variable.
          IF (LELAM) THEN
            SPT(JLEV,NESM0(0))=ZMEAN(JLEV)
          ELSE
            SPT(JLEV,NASM0(0))=ZMEAN(JLEV)
          ENDIF
        ENDDO
      ENDIF

!     1.   Reset divergence and surface pressure to 0.
!          -------------------------------------------

      SPDIV(:,:)=0.
      SPSP(:)=0.

      RETURN
      END SUBROUTINE FLTLBALAD

