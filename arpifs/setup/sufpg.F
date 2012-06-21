      SUBROUTINE SUFPG

      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : LFPOS    ,LELAM    ,NPROC    ,LALLOPR
      USE YOMFPC   , ONLY : CFPFMT   ,NDOMFP
      USE YOMFPD   , ONLY : NFPSIZEG ,NLAT     ,NLON     ,NFPD1 
      USE YOMFPG   , ONLY : NFPRGPG  ,LFPOSHOR ,LFPEZO   ,LFPOSBUF
      USE YOMGEM   , ONLY : NGPTOTG
      USE YOMFPEZO , ONLY : NFPEG

#ifdef DOC

!**** *SUFPG*  - INITIALIZE OUTPUT GEOMETRY (Full-POS)

!     PURPOSE.
!     --------
!        Initialize geometry, control points inside the model area (Aladin)
!        and distribute.

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPG*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS
!        --------------------
!        See modules above

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!     Calls SUFPG1, SUFPG2, SUFPEZO, SUEFPG2.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        940408 ORIGINAL
!        9503   K.YESSAD    - Remove useless LCUD in dummy arguments of SUNMEN.
!        9607   P.Le Moigne - Computation of NFPMAX and NMFPMAX protected.
!        9702   R.ElKhatib,V.Casse - Rotation of winds + split into SUFPG1 
!               and SUFPG2
!        9703   K. YESSAD: parallelisation of FULL-POS.
!        971024 C. Fischer - add DM computation of NUMPROCFP for Aladin
!        9804   J. Latour (Fujitsu) optimizations
!        98-07-07  R. El Khatib (Move computation of NFPD1 from SUFPD)
!        98-08-10  K. YESSAD: removal of LFPOLE option.
!                  - removal of LFPOLE in YOMFPG.
!        98-08-28  R. El Khatib (case LFPMAP and more detailed comments)
!        98-09-10  G. Radnoti (call SUFPEZO and SUEFPG2 for ezone computations)
!        98-10-01  R. El Khatib (LLSAME, LFPEZO, SUEFPG3, SUMPFPOS)
!        Modified : 98-12-17  R. El Khatib (Case aladin to to arpege)
!     ------------------------------------------------------------------
#endif


      IMPLICIT LOGICAL(L)

!     IFPRGP : number of points on the global and complete output grid(s)
!     ZFPxxx : fields computed on the global output grid(s)
!     LLSAME : .TRUE. if the output grid is the same as the input one


      REAL,    ALLOCATABLE :: ZFPLA(:), ZFPLO(:)
      REAL,    ALLOCATABLE :: ZFPGM(:), ZFPNORX(:), ZFPNORY(:)

!-----------------------------------------------------------------------


!*       1. COMPUTE PARAMETERS OF OUTPUT GRID(S) (NAMELIST)
!           -----------------------------------------------

      CALL SUFPG1(IFPRGP,LLSAME,LFPEZO)
      
      IF (LFPOS.AND.IFPRGP.GT.0) THEN


!*       2. GLOBAL COORDINATES, MAP FACTOR AND RELATIVE COMPASS 
!           ---------------------------------------------------

        ALLOCATE(ZFPLA(IFPRGP))
        ALLOCATE(ZFPLO(IFPRGP))
        ALLOCATE(ZFPGM(IFPRGP))
        ALLOCATE(ZFPNORX(IFPRGP))
        ALLOCATE(ZFPNORY(IFPRGP))
        CALL SUFPG2(IFPRGP,LLSAME,LFPOSHOR,ZFPLA,ZFPLO,ZFPGM,
     &   ZFPNORX,ZFPNORY)

!       Use fullpos-shaped buffer for interpolations, biperiodicisations 
!       or sampling :
        LFPOSBUF=LFPOSHOR.OR.LFPEZO.OR.(.NOT.LLSAME)

!*       3. SELECT POINTS INSIDE THE GLOBAL MODEL DOMAIN & GLOBAL DIMENSIONS
!           ----------------------------------------------------------------

        IF (LFPOSBUF) THEN
          IF (LELAM) THEN
            CALL SUEFPG3(IFPRGP,ZFPLA,ZFPLO,ZFPGM,ZFPNORX,ZFPNORY,
     &       NFPRGPG,LFPOSHOR)
          ELSE
            NFPRGPG=IFPRGP
          ENDIF
          IF (CFPFMT.EQ.'LELAM'.OR.(LELAM.AND.(CFPFMT.EQ.'MODEL'))) THEN
            IF (NDOMFP.EQ.0.AND.NLON(1)*NLAT(1).NE.NFPSIZEG(1)) THEN
              CALL ABOR1('NDOMFP=0 BUT EXTENTION ZONE EXISTS')
            ELSEIF(NDOMFP.NE.0.AND.NLON(1)*NLAT(1).EQ.NFPSIZEG(1)) THEN
              CALL ABOR1('EXTENTION ZONE REQUESTED BUT MISSING !')
            ELSE
!             Save space for extension zone
              NFPD1=NLON(1)*NLAT(1)
            ENDIF
          ELSEIF (CFPFMT.EQ.'GAUSS'.AND.LELAM) THEN
!           Save space for background data
            NFPD1=IFPRGP
          ELSE
            NFPD1=NFPRGPG
          ENDIF
        ELSE
          NFPRGPG=NGPTOTG
          NFPD1  =NGPTOTG
        ENDIF

        NFPEG=NFPD1-NFPRGPG

!*       4. EXTENSION ZONE : SETUP & DISTRIBUTION
!           -------------------------------------

        IF (LFPEZO) THEN
          CALL SUFPEZO(NFPD1,IFPRGP,ZFPGM,ZFPNORX,ZFPNORY)
        ENDIF


!*       5. CORE : DISTRIBUTION
!           -------------------

        CALL SUMPFPOS(LFPOSBUF,ZFPLA,ZFPLO,ZFPGM,ZFPNORX,ZFPNORY)


!*       6. FINAL PRINTS OUT
!           ----------------

        WRITE(NULOUT,'('' SUFPG PRINTS OUT : '')')
        WRITE(UNIT=NULOUT,FMT='('' LFPOSHOR = '',L2,'' LFPEZO = '',L2,
     &   '' LLSAME = '',L2,'' LFPOSBUF = '',L2)') LFPOSHOR, LFPEZO,
     &   LLSAME, LFPOSBUF
        WRITE(UNIT=NULOUT,FMT='('' NFPRGPG = '',I6,'' NFPD1 = '',I7,
     &   '' NFPEG = '',I6)') NFPRGPG, NFPD1, NFPEG

        DEALLOCATE(ZFPLA)
        DEALLOCATE(ZFPLO)
        DEALLOCATE(ZFPGM)
        DEALLOCATE(ZFPNORX)
        DEALLOCATE(ZFPNORY)

      ENDIF

! ---------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUFPG
