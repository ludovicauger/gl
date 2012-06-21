      SUBROUTINE SUJB

!**** *SUJB*   - Routine to initialize Jb management common - YOMJG
!*               Background/First Guess constraint

!     Purpose.
!     --------
!           Initialize YOMJG
!**   Interface.
!     ----------
!        *CALL* *SUJB*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!        COMMON YOMJB

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Bill Heckley   *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-06-06
!        Modified : 91-10-15 Bill Heckley and Mats Hamrud ECMWF
!                            Use of MIOLIB for IO on forecast error files
!        Bill Heckley 04:02:92 - Provision for use of either P or T as mass
!                                variable
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        D. Giard :     93-06-25 Test on NEINI, for it is too late to modify it
!        E Andersson    06:07:93 : Non-separable structure functions
!        Roberto Buizza 93-10-27 : Covariance matrix constraint when
!                                  computing optimal perturbations
!        F. Bouttier    95-02-06 : Rename routine from SUJG0 to SUJB
!                                  Add more adjustable paramters
!        L. Isaksen     96-05-05 : Adapted for Message Passing
!        E. Holm        97-11-18 : Add ozone in Jb
!        F. Rabier      98-01-06 : set switches to false when LGUESS=false
!        G. Gregoric and S. Issara 97-05   3DVAR ALADIN
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NSMAX    ,NCMAX    ,LGPO3    ,
     &            LSPO3
      USE YOMCT0   , ONLY : NCONF    ,NCNTVAR  ,LGUESS   ,LOBSC1   ,
     &            LELAM
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMJG    , ONLY : LIOFCE   ,LVTPEC   ,LJGBAL   ,LINBAL   ,
     &            LUVPAT   ,L3DBGERR ,LGRBTER  ,LJGFLT   ,LCFCE    ,
     &            LNONSEP  ,LNOQ     ,LSUBFG   ,LBEQLTL  ,LMVCHV   ,
     &            LJGTROP  ,LJGUTRP  ,LJGG     ,LJGR     ,LJGU     ,
     &            LFACHR   ,LRDQERR  ,LGSA     ,LSAMPL   ,LMOCV    ,
     &            LSTABAL  ,LJBTEST  ,LSPFCE   ,LJBENER  ,LFACHRO  ,
     &            LCLMSFCE ,LCORCOSU ,NFGMASS  ,NFGGRAV  ,NSUSIG   ,
     &            NGEOBAL  ,NGEOCOR  ,NJBVERB  ,NSAMPVA  ,NBIGEPS  ,
     &            NSMAEPS  ,REDNMC   ,SMAEPSM  ,SMAEPSW  ,BIGEPSM  ,
     &            BIGEPSW  ,SAMPLAT  ,SAMPLON  ,SAMPPRE  ,RAMENER  ,
     &            RSCENER  ,CIOFCE   ,NFGM     ,NOFCEF   ,NPCKFFCE ,
     &            NEXPBFCE ,RLJGMV   ,RLJGUV   ,RJGMUR   ,LFGNMI   ,
     &            LINVJGNRI
      USE YOMNMIA  , ONLY : NLEX     ,NITNMI   ,NVMODF   ,NVMODF1  ,
     &            NVMODF2  ,NVMODM   ,NVMOD    ,NVMODJB  ,LNMIRQ   ,
     &            LRPIMP   ,LNPROJ   ,LCONMO   ,LCOIMP
      USE YOMINI   , ONLY : NEINI

      IMPLICIT LOGICAL(L)
#include "namjg.h"
!      -----------------------------------------------------------

!*       1.    Set default values.
!              -------------------


!        1.1 Set implicit default values

      NFGM    = 1
      NFGMASS = 2
      NFGGRAV = -1
      NSUSIG  = 0
      NGEOBAL = 1
      NGEOCOR = 1
      NJBVERB = 1
      NBIGEPS = 10
      NSMAEPS = 106
      NSAMPVA = 3
      RLJGUV  = 5.
      RLJGMV  = 30.
      RJGMUR  = 0.
      REDNMC  = 0.9
      SMAEPSM = 0.60
      SMAEPSW = 0.30
      BIGEPSM = 0.10
      BIGEPSW = 0.05
      IF(NCMAX.NE.NSMAX)THEN
!       Constant epsbal values in the whole stretched spectrum
        SMAEPSM = 0.20
        SMAEPSW = 0.10
        BIGEPSM = 0.20
        BIGEPSW = 0.10
      ENDIF
      SAMPLAT = 45.
      SAMPLON = -30.
      SAMPPRE = 500.
      RAMENER = -1.
      RSCENER = 0.1
      LVTPEC  = .TRUE.
      LFGNMI  = .FALSE.
      LJGFLT  = .TRUE.
      LJGBAL  = .TRUE.
      LINBAL  = .FALSE.
      LGRBTER = .FALSE.
      LCFCE   = .FALSE.
      LSPFCE  = .FALSE.
      LNOQ    = .FALSE.
      LSUBFG  = .TRUE.
      LINVJGNRI = .FALSE.
      LBEQLTL = .FALSE.
      LMVCHV  = .FALSE.
      LJGTROP = .FALSE.
      LJGG    = .FALSE.
      LJGR    = .FALSE.
      LJGU    = .FALSE.
      LUVPAT  = .TRUE.
      LFACHR  = .FALSE.
      LFACHRO = .TRUE.
      LRDQERR = .FALSE.
      LSAMPL  = .FALSE.
      LMOCV   = .FALSE.
      LJBTEST = .FALSE.
      LJBENER = .FALSE.

      NPCKFFCE = 1
      NEXPBFCE = 6
      LIOFCE   = .FALSE.
      CIOFCE   = 'CFCERV'

!        1.2 Modify default values according to LECMWF

      IF (LECMWF) THEN
        IF(NCONF.NE.1.OR.LOBSC1) THEN
          NVMODF=MIN(7,NFLEVG)
          NVMODF1=NFLEVG
          NVMODF2=NFLEVG
        ENDIF
        IF(LGUESS) THEN
          LNONSEP = .TRUE.
          LJGUTRP = .FALSE.
          L3DBGERR= .TRUE.
          LCLMSFCE= .TRUE.
          LGSA    = .TRUE.
          LSTABAL = .TRUE.
          LCORCOSU= .TRUE.
        ELSE
          LNONSEP = .FALSE.
          LJGUTRP = .FALSE.
          L3DBGERR= .FALSE.
          LCLMSFCE= .FALSE.
          LGSA    = .FALSE.
          LSTABAL = .FALSE.
          LCORCOSU= .FALSE.
        ENDIF
      ELSE
        LNONSEP = .FALSE.
        LJGUTRP = .TRUE.
        L3DBGERR= .FALSE.
        LCLMSFCE= .FALSE.
        LGSA    = .FALSE.
        LSTABAL = .FALSE.
        LCORCOSU= .FALSE.
        REDNMC  =  1.0
      ENDIF

!      -----------------------------------------------------------

!*       2.    Read NAMELIST
!              -------------

      CALL POSNAM(NULNAM,'NAMJG')
      READ(NULNAM,NAMJG)

!      -----------------------------------------------------------

!*       3.    Processing of namelist parameters
!              ---------------------------------


!           3.1 Modify default settings for treatment of forecast errors
!               --------------------------------------------------------

      IF (NCNTVAR.EQ.1) LCFCE = .TRUE.
      L3DBGERR = L3DBGERR .AND. .NOT.LCFCE

!*        Do the normalization by background errors in spectral space
!*        if the user has asked for it (by setting LSPFCE=.T. in the
!*        namelist) or if compatible with LCFCE etc.

      LLSPOK = .NOT.(LJGTROP.OR.LJGUTRP .OR. .NOT.LCFCE .OR. .NOT.LNOQ)
      LSPFCE = LSPFCE .OR. LLSPOK

      IF (LJGBAL) THEN
        IF (LMVCHV) LJGFLT = .FALSE.
        NFGM = 1
      ELSE
        LJGFLT = .FALSE.
      ENDIF

!*       3.2   Modify NMI settings if necessary
!              --------------------------------

      WRITE(NULOUT,'('' *** Warning NMI settings possibly '',
     &          ''changed by SUJB ***'')')
!     NITNMI MUST BE SET TO CORRECT VALUE TO ALLOW
!     APPROPRIATE SPACE FOR TRAJECTORY (*SUALLT*)
      IITNMI = NITNMI
      IF (NCONF/100.EQ.1) THEN
        IF (.NOT.LNMIRQ) NITNMI = 0
        IF (LNPROJ .OR. LJGBAL .OR. LFGNMI) NITNMI = MAX(NITNMI,1)
        IF (.NOT.LNMIRQ .AND. .NOT.LNPROJ .AND. .NOT.LFGNMI  .AND.
     &      .NOT.LJGBAL .AND. NCNTVAR.EQ.2                  ) THEN
          NITNMI = 1
        ENDIF
        IF (IITNMI.NE.NITNMI) THEN
          WRITE(NULOUT,'('' NITNMI='',I3)') NITNMI
        ENDIF
      ENDIF
      IF (NCONF/100.EQ.1 .AND. LGUESS.AND.LJGBAL) THEN
        IF (NEINI.NE.3 .AND. .NOT. LELAM)
     &     CALL ABOR1(' NEINI MUST BE 3 IF LGUESS.AND.LJGBAL')
        IF (LRPIMP) LCOIMP = .TRUE.
        IF (.NOT.LRPIMP .OR. (LRPIMP .AND.NLEX.NE.0)) LCONMO=.TRUE.
        WRITE(NULOUT,'('' NEINI='',I1,'', LCOIMP='',L1)') NEINI,LCOIMP
        IF (NVMODF .GT.NFLEVG  ) NVMODF  = NFLEVG
        IF (NVMODF1.GT.NFLEVG  ) NVMODF1 = NFLEVG
        IF (NVMODF2.GT.NFLEVG+1) NVMODF2 = NFLEVG + 1
        IF (NVMODF .LE.0) NVMODF  = MIN(7,NFLEVG)
        IF (NVMODF1.LE.0) NVMODF1 = MIN(5,NFLEVG)
        IF (NVMODF2.LE.0) NVMODF2 = MIN(8,NFLEVG+1)
        IF (NVMODF2.LE.NVMODF1) NVMODF2 = NVMODF1 + 1
        NVMODM = MAX(NVMOD,NVMODF)
        WRITE(NULOUT,'('' LCONMO='',L1,'', NVMODM='',I3)')LCONMO,NVMODM
        WRITE(NULOUT,'('' NVMODF ='',I3,'' NVMODF1='',I3,'' NVMODF2='',
     &   I3)') NVMODF,NVMODF1,NVMODF2
      ENDIF
      NVMODJB=NVMODF2-1
      WRITE(NULOUT,FMT='('' NVMODJB ='',I3)') NVMODJB

!        3.3 Size of Background Error Buffer

      IF (LSTABAL) THEN
        IF (LSPO3) THEN
          NOFCEF = 5*NFLEVG+1
        ELSE
          NOFCEF = 4*NFLEVG+1
        ENDIF
      ELSE
        NOFCEF   = 3*NFLEVG
      ENDIF

!        3.4 Namelist checking

!             Non-separable correlations are not yet implemented
!             in stretched geometry
      IF(( LNONSEP .AND. (NCMAX.NE.NSMAX)).AND..NOT.LELAM)
     &  CALL ABOR1('STRETCHED NONSEP. CORRELS. ARE NOT IMPLEMENTED')

!             LSTABAL is supposed to replace LJGTROP/JGUTRP fixes
      IF(LSTABAL.AND.(LJGTROP.OR.LJGUTRP)) CALL ABOR1(
     &    ' LSTABAL is incompatible with LJGTROP and LJGUTRP')

      IF (LSTABAL.AND..NOT.LUVPAT)
     &  CALL ABOR1 ('LUVPAT==.F. is incompatible with LSTABAL==.T.')

!     ------------------------------------------------------------------

!*       4.    Print final values.
!              -------------------

      WRITE(UNIT=NULOUT,FMT='(/,'' NAMELIST NAMJG  '')')
      WRITE(NULOUT,NAMJG)

      IF (LSAMPL) THEN
        WRITE(NULOUT,*) ' A Jb structure function will be sampled at :'
        WRITE(NULOUT,'(''lat='',F10.2,'' lon='',F10.2,'' p='',F11.2,
     &           '' variable='',I5)') SAMPLAT,SAMPLON,SAMPPRE,NSAMPVA
      ENDIF
      IF (LCFCE) THEN
        WRITE(NULOUT,
     &   '('' Background errors will be horizontally averaged'')')
      ENDIF
      IF (LSPFCE) THEN
        WRITE(NULOUT,
     &   '('' Background error normalization in spectral space'')')
      ENDIF
      IF (LNONSEP) THEN
        WRITE(NULOUT,
     &   '('' Non-Separable Structure Functions will be used'')')
      ENDIF
      IF (LJGUTRP) THEN
        WRITE(NULOUT,
     &   '('' Special Jb with univariate increments in Tropics'')')
      ENDIF
      IF (LJGTROP) THEN
        WRITE(NULOUT,
     &   '('' Special Jb to have balanced increments in Tropics'')')
      ENDIF
      IF (LSTABAL) WRITE(NULOUT,*)
     &   ' Jb is using a statistical balance formulation (J. Derber)'
      IF (NFGM.EQ.1) THEN
        WRITE(NULOUT,'('' The mass variable P will be used for the '',
     &            ''Jb computations'')')
      ELSE
        WRITE(NULOUT,'('' The mass variables T and Ps will be used  '',
     &            ''for the Jb computations'')')
      ENDIF

!      -----------------------------------------------------------------

      RETURN
      END SUBROUTINE SUJB

