      SUBROUTINE FLTLBAL


      USE YOMDIM   , ONLY : NFLEVL   ,NFLSUR   ,NSMAX    ,NSPEC2   ,
     &            NCMAX    ,NCPEC2   ,NTMAX    ,NTPEC2   ,NUMP     ,
     &            NUMCP    ,NUMTP    ,NMSMAX
      USE YOMGEM   , ONLY : RLOCEN
      USE YOMCT0   , ONLY : LMESSP   ,LELAM
      USE YOMLUN   , ONLY : NULOUT   ,NULDILA  ,NULROTC
      USE YOMLAP   , ONLY : NASM0    ,NACM0    ,NATM0    ,NVALUE   ,
     &            NSTREL   ,MYMS     ,RLAPIN   ,RCAPDI
      USE YEMLAP   , ONLY : NESM0
      USE YOMJG    , ONLY : NGEOBAL
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPSP
      USE YOMMP    , ONLY : MYSETW   ,NPROCM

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
!     96-02-20  L.Isaksen        Adapted for Message Passing
!     96-04-04  L.Isaksen        add an argument to BALADS interface
!     97-05-14  S. Issara       3DVAR ALADIN
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
      REAL ZMEAN(NFLEVL)
      REAL ZTVOR(NFLEVL,NTPEC2),ZCVOR(NFLEVL,NCPEC2)
      REAL ZTT(NFLEVL,NTPEC2),ZCT(NFLEVL,NCPEC2)

!     1.   Reset divergence and surface pressure to 0.
!          -------------------------------------------

      SPDIV(:,:)=0.
      SPSP(:)=0.

!     2.   Security on mean vorticity and SPT mean.
!          ----------------------------------------

      DO JLEV=1,NFLEVL
        IF (MYSETW.EQ.NPROCM(0)) THEN
          IF (LELAM) THEN
            SPVOR(JLEV,NESM0(0)) = 0.
          ELSE
            SPVOR(JLEV,NASM0(0)) = 0.
          ENDIF
!     Here SPT mean is temporarily removed from the control variable.
          IF (LELAM) THEN
            ZMEAN(JLEV)=SPT(JLEV,NESM0(0))
          ELSE
            ZMEAN(JLEV)=SPT(JLEV,NASM0(0))
          ENDIF
        ENDIF
      ENDDO

!     3. Spectral balance on work sphere.
!        --------------------------------

      IF(NGEOBAL.EQ.1)THEN
!           Overwrite SPT with BAL(VOR)
        IF (LELAM) THEN
           CALL EBALADS(.FALSE.,1.,NFLEVL,NFLSUR,NUMP,
     &              NMSMAX,NESM0,NSPEC2,SPVOR,SPT)
        ELSE
          CALL BALADS(.FALSE.,1.,NFLEVL,NFLSUR,NUMP,
     &              NSMAX,NASM0,NSPEC2,SPVOR,SPT)
        ENDIF

!     4. Spectral balance on geographical sphere using TRAGEO.
!        -----------------------------------------------------

      ELSEIF(NGEOBAL.EQ.2)THEN

!            4.1. Compute vorticity on geographical sphere
!                 using transform on streamfunction

        ZTVOR(:,:)=0.
        DO JLEV=1,NFLEVL
          DO JNM=1,NSPEC2
            ZTVOR(JLEV,NSTREL(JNM))=SPVOR(JLEV,JNM)*RLAPIN(NVALUE(JNM))
          ENDDO
        ENDDO
        CALL TRAGEO(NULROTC,.FALSE.,NULDILA,.FALSE.,NULOUT,LMESSP,
     &              NFLEVL,NFLSUR,
     &              NTMAX,NATM0,NTPEC2,NUMTP,NCMAX,NACM0,NCPEC2,
     &              NUMCP,MYMS,1,1,1,RLOCEN,0.,ZTVOR,ZCVOR)
        DO JLEV=1,NFLEVL
          DO JNM=1,NCPEC2
            ZCVOR(JLEV,JNM)=ZCVOR(JLEV,JNM)*RCAPDI(NVALUE(JNM))
          ENDDO
        ENDDO

!            4.2   Balance on geographical sphere

        CALL BALADS(.FALSE.,1.,NFLEVL,NFLEVL,NUMP,
     &              NCMAX,NACM0,NCPEC2,ZCVOR,ZCT)

!            4.3   Overwrite SPT with BAL(VOR) on work sphere

        CALL TRAGEO(NULROTC,.FALSE.,NULDILA,.FALSE.,NULOUT,LMESSP,
     &            NFLEVL,NFLSUR,
     &            NTMAX,NATM0,NTPEC2,NUMTP,NCMAX,NACM0,
     &            NCPEC2,NUMCP,MYMS,1,1,-1,RLOCEN,0.,ZTT,ZCT)
        DO JLEV=1,NFLEVL
          DO JNM=1,NSPEC2
            SPT(JLEV,JNM)=ZTT(JLEV,NSTREL(JNM))
          ENDDO
        ENDDO

!     5. Spectral geographical balance directly on work sphere.
!        ------------------------------------------------------

      ELSEIF(NGEOBAL.EQ.3)THEN
        CALL ABOR1('NGEOBAL=3 IS NOT IMPLEMENTED')
      ENDIF

!     6. Restore the SPT mean.
!        ---------------------

      IF (MYSETW.EQ.NPROCM(0)) THEN
        DO JLEV=1,NFLEVL
!         Here SPT mean comes back into the control variable.
          IF (LELAM) THEN
            SPT(JLEV,NESM0(0))=ZMEAN(JLEV)
          ELSE
            SPT(JLEV,NASM0(0))=ZMEAN(JLEV)
          ENDIF
        ENDDO
      ENDIF

      RETURN
      END SUBROUTINE FLTLBAL
