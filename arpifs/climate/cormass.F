      SUBROUTINE CORMASS


      USE YOMLUN   , ONLY : NULOUT   ,NTRJSH   ,NINISH
      USE YOMCT0   , ONLY : CNMEXP   ,NSTOP
      USE YOMOP    , ONLY : CFNSH    ,LINC     ,NLPATH
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDIM   , ONLY : NDGL     ,NFLEV    ,NSMAX    ,NSEFRE   ,
     &            NSPEC2   ,NS3D     ,NS2D
      USE YOMLAP   , ONLY : NASM0    ,NSPINDX
      USE YOMDYN   , ONLY : NLOSP    ,TSTEP
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,VBH      ,VAH      ,
     &            NBDYSZ
      USE YOMLEG   , ONLY : RW
      USE YOMGC    , ONLY : GM

#ifdef DOC

!**** *CORMASS*  - COMPUTE THE MASS CORRECTION FOR LONG CLIMATIC RUNS 

!     Purpose.
!     --------
!     This program computes the change in dry surface pressure
!     between two *FA* files at two different times. A uniform 
!     correction is apply to the second *FA* files in order to
!     keep the dry-air total mass constant : it becomes a new
!     starting files which is used for a new step of long 
!     climatic runs.



!**   Interface.
!     ----------
!        *CALL* *CORMASS

!        Explicit arguments :     NONE
!        --------------------

!        Implicit arguments :     Two names of field
!        --------------------

!     Method.
!     -------
!     - Open the initial and final *FA* history files 
!     - Extract surface pressure and upper-air specific humidity
!       spectral fields from the *FA1* and *FA2* (t2>t1) history files ;
!     - Go to grid point space (SPEREE) ;
!     -   Compute the total vapor water fields for the two files (Pvap),
!         then the dry-air surface pressure fields (Pdry = P - Pvap) for
!         the two files also ;
!     -   Uniformally apply the dry-air mass correction to the surface 
!         pressure field of the *FA2* files in order to cancel out the
!         mass tendency. Delta = (Pdry)2 - (Pdry)1  and the correction 
!         is : (P)2-new = (P)2-old - Delta.
!     - Go back to spectral  space (REESPE) ;
!     - Write the new surface pressure field on the *FA2* files.
!     - Close the initial and final *FA* history files 

!     Externals.
!     ----------
!          FAITOU
!          FADIES
!          FACILE
!          FAIRME


!     Reference.
!     ----------
!        CLIMAT-ARPEGE documentation (Meteo-France, CNRM/GMGEC/EAC)

!     Author.
!     -------
!        Pascal MARQUET  *Meteo-France*

!     Modifications.
!     --------------
!        Original : 95-11-09
!        Modified : 96-05-29 M.Deque  P.Marquet (phasing to cycle 15)

!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      INTEGER   IDATEF(11)
      CHARACTER CLLECI*16,  CLLECF*16
      CHARACTER CLFNISH*16, CLFNSH*210
      INTEGER   INLOPA(500),INOZPA(500)
      REAL      ZSINLA(500),ZAHYBR(100),ZBHYBR(100)

      REAL PSPSPI(NSPEC2), PSPSPF(NSPEC2)
      REAL ZSPEC (NSPEC2), ZSPQ  (NSPEC2)

      REAL ZREE  (NBDYSZ)
      REAL ZPSI  (NBDYSZ), ZPSF  (NBDYSZ)
      REAL ZPVI  (NBDYSZ), ZPVF  (NBDYSZ)
      REAL ZDPI  (NBDYSZ), ZDPF  (NBDYSZ)
      REAL ZPDRYI(NBDYSZ), ZPDRYF(NBDYSZ)

!     ------------------------------------------------------------------

!*       1.    START OF ROUTINE.
!              -----------------

!*       1.1   INITIALISISATIONS
!               - - - - - - - - 
      WRITE(NULOUT,*) ' '
      WRITE(NULOUT,*) ' '
      WRITE(NULOUT,*) '    ====================================== '
      WRITE(NULOUT,*) '    =======  ENTRANCE IN CORMASS  ======== '
      WRITE(NULOUT,*) '    ====================================== '
      WRITE(NULOUT,*) ' '
      NSTEP=NSTOP
      LLT=.TRUE.
      LLF=.FALSE.
      IREP=0
      INIMES=1
      INBARP = NFLEV * NS3D + NS2D
      INBARI=0
      IOS=0
      LLEXIST=.FALSE.
      LLOPNED=.FALSE.
      CLLECI='CADRE LECTURE I'
      CLLECF='CADRE LECTURE F'
      INXLON=0
      INLATI=0

!*       1.2   OPEN INITIAL TRAJECTORY FILE. (see UPDTIDE or WRSFP)
!               - - - - - - - - - - - - - - - - - - - - - - - - - 
      CLFNISH='ICMSH'//CNMEXP(1:4)//'INIT'
      INQUIRE(FILE=CLFNISH, IOSTAT=IOS, EXIST=LLEXIST, OPENED=LLOPNED)
      IF (IOS.EQ.0) THEN
        IF (LLEXIST) THEN
          IF (.NOT.LLOPNED) THEN
            CALL FAITOU(IREP,NINISH,.TRUE.,CLFNISH,'OLD',.TRUE.,
     &       .TRUE.,INIMES,INBARP,INBARI,CLLECI)
          ELSE
            CALL FAIRME(IREP,NINISH,'UNKNOWN')
            CALL FAITOU(IREP,NINISH,.TRUE.,CLFNISH,'OLD',.TRUE.,
     &       .TRUE.,INIMES,INBARP,INBARI,CLLECI)
          ENDIF
          CALL LFIMST(IREP,NINISH,.FALSE.)
          IF (LRFILAF) CALL LFILAF(IREP,NINISH,.FALSE.)
          CALL FADIES(IREP,NINISH,IDATEF)
          WRITE (NULOUT,'(1X,'' '')')
          WRITE (NULOUT,'(1X,'' INITIAL FILE : '')')
          WRITE (NULOUT,'(1X,'' YEAR     : '',I4,''  '')') IDATEF(1)
          WRITE (NULOUT,'(1X,'' MONTH    : '',I4,''  '')') IDATEF(2)
          WRITE (NULOUT,'(1X,'' DAY      : '',I4,''  '')') IDATEF(3)
          WRITE (NULOUT,'(1X,'' HOUR     : '',I4,'' h'')') IDATEF(4)
          WRITE (NULOUT,'(1X,'' SECOND   : '',I4,'' s'')') IDATEF(5)
          WRITE (NULOUT,'(1X,'' FORECAST : '',I4,'' h'')') IDATEF(7)
          WRITE (NULOUT,'(1X,'' '')')
        ELSE
          CALL ABORT('NINISH FILE DOES NOT EXIST (IN CORMASS)')
        ENDIF
      ELSE
        CALL ABORT('ERROR IN INQUIRING NINISH FILE (IN CORMASS)')
      ENDIF

!*       1.3   OPEN FINAL TRAJECTORY FILE.  (see WRMLPPA*)
!               - - - - - - - - - - - - - - - - - - - - - - - 
      CLFNSH(1:NLPATH+4)=CFNSH(1:NLPATH+4)
      IINC=0
      IF (NSTEP.LT.0) THEN
        WRITE(CLFNSH(NLPATH+5:),'(I5.4)') NSTEP
      ELSE
        IF (LINC) THEN
          IINC=NINT(REAL(NSTEP)*TSTEP/3600.)
        ELSE
          IINC=NSTEP
        ENDIF
        WRITE(CLFNSH(NLPATH+5:),'(''+'',I4.4)') IINC
      ENDIF
      INQUIRE(FILE=CLFNSH, IOSTAT=IOS, EXIST=LLEXIST, OPENED=LLOPNED)
      IF (IOS.EQ.0) THEN
        IF (LLEXIST) THEN
          IF (.NOT.LLOPNED) THEN
            CALL FAITOU(IREP,NTRJSH,.TRUE.,CLFNSH,'OLD',.TRUE.,
     &       .TRUE.,INIMES,INBARP,INBARI,CLLECF)
          ELSE
            CALL FAIRME(IREP,NTRJSH,'UNKNOWN')
            CALL FAITOU(IREP,NTRJSH,.TRUE.,CLFNSH,'OLD',.TRUE.,
     &       .TRUE.,INIMES,INBARP,INBARI,CLLECF)
          ENDIF
          CALL LFIMST(IREP,NTRJSH,.FALSE.)
          IF (LRFILAF) CALL LFILAF(IREP,NTRJSH,.FALSE.)
          CALL FADIES(IREP,NTRJSH,IDATEF)
          WRITE (NULOUT,'(1X,'' '')')
          WRITE (NULOUT,'(1X,'' FINAL FILE : '')')
          WRITE (NULOUT,'(1X,'' YEAR     : '',I4,''  '')') IDATEF(1)
          WRITE (NULOUT,'(1X,'' MONTH    : '',I4,''  '')') IDATEF(2)
          WRITE (NULOUT,'(1X,'' DAY      : '',I4,''  '')') IDATEF(3)
          WRITE (NULOUT,'(1X,'' HOUR     : '',I4,'' h'')') IDATEF(4)
          WRITE (NULOUT,'(1X,'' SECOND   : '',I4,'' s'')') IDATEF(5)
          WRITE (NULOUT,'(1X,'' FORECAST : '',I4,'' h'')') IDATEF(7)
          WRITE (NULOUT,'(1X,'' '')')
        ELSE
          CALL ABORT('NTRJSH FILE DOES NOT EXIST (IN CORMASS)')
        ENDIF
      ELSE
        CALL ABORT('ERROR IN INQUIRING NTRJSH FILE (IN CORMASS)')
      ENDIF

!*       1.4   CHECK THE INITIAL TRAJECTORY FILE.  (see CPREP3)
!               - - - - - - - - - - - - - - - - - - - - - - -
      WRITE(NULOUT,*) ' CHECK INITIAL FILE :  '

      CALL FACIES(CLLECI,ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,ITRONC,
     & INLATI,INXLON,INLOPA,INOZPA,ZSINLA,INIVER,ZREFER,ZAHYBR,
     & ZBHYBR,.FALSE.)

      ZEPS2=1.E-10
      IF (INLOPA(1).NE.INXLON) THEN
        IF(INLOPA(1).EQ.16) THEN
          IHTYP = 1
          WRITE(NULOUT,*) '   FILE HAS REDUCED GRID '
        ELSE
          IHTYP = 2
          WRITE(NULOUT,*) '   FILE HAS REDUCED GRID - ECMWF'
        ENDIF
      ELSE
        WRITE(NULOUT,*)    '   FILE HAS COMPLETE GRID '
        IHTYP = 0
      ENDIF
      IF (ZSINLA(1).GT.1.-ZEPS2) THEN
        LLFICP=.TRUE.
        WRITE(NULOUT,*)    '   FILE CONTAINS POLES '
        IPLUS=1
        IST=INLOPA(1)+1
      ELSE
        LLFICP=.FALSE.
        WRITE(NULOUT,*)    '   FILE DOES NOT CONTAIN POLES '
        IPLUS=0
        IST=1
      ENDIF
      IF (LLFICP.AND.INLATI.NE.NDGL+2) THEN
        WRITE(NULOUT,*)    '   INTERNAL FILE INCONSISTENCY '
        CALL ABORT
      ELSEIF (.NOT.LLFICP.AND.INLATI.NE.NDGL) THEN
        WRITE(NULOUT,*)    '   INTERNAL FILE INCONSISTENCY '
        CALL ABORT
      ENDIF


!*       1.5   CHECK THE FINAL TRAJECTORY FILE.  (see CPREP2)
!               - - - - - - - - - - - - - - - - - - - - - - 
      WRITE(NULOUT,*) ' CHECK FINAL FILE :  '

      CALL FACIES(CLLECF,ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,ITRONC,
     & INLATI,INXLON,INLOPA,INOZPA,ZSINLA,INIVER,ZREFER,ZAHYBR,
     & ZBHYBR,.FALSE.)

      ZEPS2=1.E-10
      IF (INLOPA(1).NE.INXLON) THEN
        IF(INLOPA(1).EQ.16) THEN
          IHTYP = 1
          WRITE(NULOUT,*) '   FILE HAS REDUCED GRID '
        ELSE
          IHTYP = 2
          WRITE(NULOUT,*) '   FILE HAS REDUCED GRID - ECMWF'
        ENDIF
      ELSE
        WRITE(NULOUT,*)    '   FILE HAS COMPLETE GRID '
        IHTYP = 0
      ENDIF
      IF (ZSINLA(1).GT.1.-ZEPS2) THEN
        LLFICP=.TRUE.
        WRITE(NULOUT,*)    '   FILE CONTAINS POLES '
        IPLUS=1
        IST=INLOPA(1)+1
      ELSE
        LLFICP=.FALSE.
        WRITE(NULOUT,*)    '   FILE DOES NOT CONTAIN POLES '
        IPLUS=0
        IST=1
      ENDIF
      IF (LLFICP.AND.INLATI.NE.NDGL+2) THEN
        WRITE(NULOUT,*)    '   INTERNAL FILE INCONSISTENCY '
        CALL ABORT
      ELSEIF (.NOT.LLFICP.AND.INLATI.NE.NDGL) THEN
        WRITE(NULOUT,*)    '   INTERNAL FILE INCONSISTENCY '
        CALL ABORT
      ENDIF

!     ------------------------------------------------------------------

!*       2.    EXTRACT THE SURFACE PRESSURE.  (see SUSPECA*)
!              ---------------------------------------------

      CALL FACILE(IREP,NINISH,'SURF',1,'PRESSION',ZSPEC,.TRUE.)
      CALL SPREORD(1,ZSPEC,PSPSPI)
      CALL FACILE(IREP,NTRJSH,'SURF',1,'PRESSION',ZSPEC,.TRUE.)
      CALL SPREORD(1,ZSPEC,PSPSPF)

!     CHANGE SURFACE PRESSURE VARIABLE IF NEEDED ACCORDING TO THE MEAN
!     VALUE : >80000 => SUFACE PRESSURE  ; <80000 => ITS LOGARITHM

      WRITE(NULOUT,*) '  '
      WRITE(NULOUT,*) ' READ SURF PRESSURE ON INITIAL FILE :  '

      IF(PSPSPI(NASM0(0)).GT.8.E+4) THEN
        WRITE(NULOUT,*) '   KEEP PS  '
        CALL SPEREESM(1,1,PSPSPI,ZPSI,.FALSE.)
      ELSE
        WRITE(NULOUT,*) '   CHANGE : LN(PS) --> PS  '
        CALL SPEREESM(1,1,PSPSPI,ZREE,.FALSE.)
        DO JGL=1,NDGL
          DO JLON=1,NLOEN(JGL)
            ZPSI(JLON+NSTAGP(JGL)) = EXP(ZREE(JLON+NSTAGP(JGL)))
          ENDDO
        ENDDO
      ENDIF

      WRITE(NULOUT,*) ' READ SURF PRESSURE ON FINAL FILE :  '

      IF(PSPSPF(NASM0(0)).GT.8.E+4) THEN
        WRITE(NULOUT,*) '   KEEP PS  '
        CALL SPEREESM(1,1,PSPSPF,ZPSF,.FALSE.)
      ELSE
        WRITE(NULOUT,*) '   CHANGE : LN(PS) --> PS  '
        CALL SPEREESM(1,1,PSPSPF,ZREE,.FALSE.)
        DO JGL=1,NDGL
          DO JLON=1,NLOEN(JGL)
            ZPSF(JLON+NSTAGP(JGL)) = EXP(ZREE(JLON+NSTAGP(JGL)))
          ENDDO
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

!*       3.    COMPUTE THE TOTAL MASS OF WATER VAPOR.  (see SUSPECA*)
!              ------------------------------------------------------
      WRITE(NULOUT,*) '  '
      WRITE(NULOUT,*) ' COMPUTE THE TOTAL WATER VAPOR MASS '

      ISEFRE=(NSMAX+1)*(NSMAX+1)

      DO JGL=1,NDGL
        DO JLON=1,NLOEN(JGL)
          ZPVI(JLON+NSTAGP(JGL)) = 0.
          ZPVF(JLON+NSTAGP(JGL)) = 0.
        ENDDO
      ENDDO

      DO JLEV=1,NFLEV

!        *** Compute pressure difference accross layers *** 
        ZDA=VAH(JLEV)-VAH(JLEV-1)
        ZDB=VBH(JLEV)-VBH(JLEV-1)
        DO JGL=1,NDGL
          DO JLON=1,NLOEN(JGL)
            ZDPI(JLON+NSTAGP(JGL))=ZDA+ZDB*ZPSI(JLON+NSTAGP(JGL))
            ZDPF(JLON+NSTAGP(JGL))=ZDA+ZDB*ZPSF(JLON+NSTAGP(JGL))
          ENDDO
        ENDDO

!        *** Read the specific humidity for initial file *** 
!        *** Go to Gauss grid point space *** 
!        *** Sum the water vapor mass     *** 
        CALL FACILE(IREP,NINISH,'S',JLEV,'HUMI.SPECIFIQUE',ZSPEC,LLT)
!        DO JSE=1,MIN(NSEFRE,ISEFRE)
!           ZSPQ(NSPINDX(JSE)) = ZSPEC(JSE)
!        END DO
        CALL SPREORD(1,ZSPEC,ZSPQ)
        CALL SPEREESM(1,1,ZSPQ,ZREE,.FALSE.)
        DO JGL=1,NDGL
          DO JLON=1,NLOEN(JGL)
            ZPVI(JLON+NSTAGP(JGL))=ZPVI(JLON+NSTAGP(JGL))
     &     +ZREE(JLON+NSTAGP(JGL))*ZDPI(JLON+NSTAGP(JGL))
          ENDDO
        ENDDO

!        *** Read the specific humidity for final file ***  
!        *** Go to Gauss grid point space *** 
!        *** Sum the water vapor mass     ***
        CALL FACILE(IREP,NTRJSH,'S',JLEV,'HUMI.SPECIFIQUE',ZSPEC,LLT)
!        DO JSE=1,MIN(NSEFRE,ISEFRE)
!           ZSPQ(NSPINDX(JSE)) = ZSPEC(JSE)
!        END DO
        CALL SPREORD(1,ZSPEC,ZSPQ)
        CALL SPEREESM(1,1,ZSPQ,ZREE,.FALSE.)
        DO JGL=1,NDGL
          DO JLON=1,NLOEN(JGL)
            ZPVF(JLON+NSTAGP(JGL))=ZPVF(JLON+NSTAGP(JGL))
     &     +ZREE(JLON+NSTAGP(JGL))*ZDPF(JLON+NSTAGP(JGL))
          ENDDO
        ENDDO

      ENDDO


!     ------------------------------------------------------------------

!*       4.    COMPUTE THE MASS INTEGRAL OF DRY AIR.
!              -------------------------------------

      WRITE(NULOUT,*) ' COMPUTE THE MASS INTEGRAL OF DRY AIR '

      DO JGL=1,NDGL
        DO JLON=1,NLOEN(JGL)
          ZPDRYI(JLON+NSTAGP(JGL)) = ZPSI(JLON+NSTAGP(JGL)) 
     &     - ZPVI(JLON+NSTAGP(JGL))
          ZPDRYF(JLON+NSTAGP(JGL)) = ZPSF(JLON+NSTAGP(JGL)) 
     &     - ZPVF(JLON+NSTAGP(JGL))
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*       5.    COMPUTE AVERAGE CORRECTION OF MASS. (see ZODIGI, ZODIA)
!              -------------------------------------------------------

      WRITE(NULOUT,*) ' COMPUTE AVERAGE CORRECTION OF MASS '

      ZAPSI=0.
      ZAPSF=0.
      ZAPDRYI=0.
      ZAPDRYF=0.
      DO JGL=1,NDGL
        DO JLON=1,NLOEN(JGL)
          ZAPSI = ZAPSI + ZPSI(JLON+NSTAGP(JGL))
     &     * RW(JGL) / GM(JLON+NSTAGP(JGL))**2 / REAL(NLOEN(JGL)) 
          ZAPSF = ZAPSF + ZPSF(JLON+NSTAGP(JGL))
     &     * RW(JGL) / GM(JLON+NSTAGP(JGL))**2 / REAL(NLOEN(JGL))
          ZAPDRYI = ZAPDRYI + ZPDRYI(JLON+NSTAGP(JGL))
     &     * RW(JGL) / GM(JLON+NSTAGP(JGL))**2 / REAL(NLOEN(JGL))
          ZAPDRYF = ZAPDRYF + ZPDRYF(JLON+NSTAGP(JGL))
     &     * RW(JGL) / GM(JLON+NSTAGP(JGL))**2 / REAL(NLOEN(JGL))
        ENDDO
      ENDDO

      ZAPCORM = - ZAPDRYF + ZAPDRYI 
      ZZNEW   =   ZAPSF   + ZAPCORM

      WRITE (NULOUT,*) '  '
      WRITE (NULOUT,'(1X,'' MEAN INIT. TOT PRESSURE '',f19.8)') ZAPSI
      WRITE (NULOUT,'(1X,'' MEAN FINAL TOT PRESSURE '',f19.8)') ZAPSF
      WRITE (NULOUT,*) '  '
      WRITE (NULOUT,'(1X,'' MEAN INIT. DRY PRESSURE '',f19.8)') ZAPDRYI
      WRITE (NULOUT,'(1X,'' MEAN FINAL DRY PRESSURE '',f19.8)') ZAPDRYF
      WRITE (NULOUT,*) '  '
      WRITE (NULOUT,'(1X,'' OLD MEAN FINAL TOT PRES '',f19.8)') ZAPSF
      WRITE (NULOUT,'(1X,'' MEAN CORR. OF  DRY PRES '',f19.8)') ZAPCORM
      WRITE (NULOUT,'(1X,'' NEW MEAN FINAL TOT PRES '',f19.8)') ZZNEW
      WRITE (NULOUT,*) '  '

!     ---------
      LLTEST=LLF
!     ---------
      ZAUN=0.
      ZALPSI=0.
      ZALPSF=0.
      ZZLPSI = PSPSPI(NASM0(0))
      ZZLPSF = PSPSPF(NASM0(0))
!     ---------------
      IF (LLTEST) THEN
!     ---------------
        DO JGL=1,NDGL
          DO JLON=1,NLOEN(JGL)
            ZAUN  = ZAUN  + 1.
     &       * RW(JGL) / GM(JLON+NSTAGP(JGL))**2 / REAL(NLOEN(JGL))
            ZALPSI  = ZALPSI  + LOG( ZPSI(JLON+NSTAGP(JGL)) )
     &       * RW(JGL) / GM(JLON+NSTAGP(JGL))**2 / REAL(NLOEN(JGL))
            ZALPSF  = ZALPSF  + LOG( ZPSF(JLON+NSTAGP(JGL)) )
     &       * RW(JGL) / GM(JLON+NSTAGP(JGL))**2 / REAL(NLOEN(JGL))
          ENDDO
        ENDDO
        ZALPSI=EXP(ZALPSI)
        ZALPSF=EXP(ZALPSF)
        ZZLPSI=EXP(ZZLPSI)
        ZZLPSF=EXP(ZZLPSF)
        WRITE (NULOUT,*) '  '
        WRITE (NULOUT,'(1X,'' 1. = ? '',f19.8)') ZAUN
        WRITE (NULOUT,*) '  '
        WRITE (NULOUT,'(1X,'' INIT. TOTAL PRESS 1 '',f19.8)') ZZLPSI
        WRITE (NULOUT,'(1X,'' INIT. TOTAL PRESS 2 '',f19.8)') ZALPSI
        WRITE (NULOUT,*) '  '
        WRITE (NULOUT,'(1X,'' FINAL TOTAL PRESS 1 '',f19.8)') ZZLPSF
        WRITE (NULOUT,'(1X,'' FINAL TOTAL PRESS 2 '',f19.8)') ZALPSF
        WRITE (NULOUT,*) '  '
!     -----
      ENDIF
!     -----

!     ------------------------------------------------------------------

!*       6.    MAKE THE CORRECTION OF MASS AND WRITE ON *FA* FINAL FILE.
!              ---------------------------------------------------------

      WRITE(NULOUT,*) ' MAKE THE CORRECTION OF MASS '
      WRITE(NULOUT,*) ' WRITE ON *FA* FINAL FILE '

!     NLOSP=1 : SUFACE PRESSURE 
      IF (NLOSP.EQ.1) THEN
        DO JGL=1,NDGL
          DO JLON=1,NLOEN(JGL)
            ZPSF(JLON+NSTAGP(JGL)) = ZPSF(JLON+NSTAGP(JGL)) + ZAPCORM
          ENDDO
        ENDDO
!     NLOSP=0 : ITS LOGARITHM
      ELSEIF (NLOSP.EQ.0) THEN
        DO JGL=1,NDGL
          DO JLON=1,NLOEN(JGL)
            ZPSF(JLON+NSTAGP(JGL)) = LOG(ZPSF(JLON+NSTAGP(JGL))+ZAPCORM)
          ENDDO
        ENDDO
      ELSE
        WRITE(NULOUT,*)    '   WRONG VALUE FOR NLOSP '
        CALL ABORT
      ENDIF

!     Go back to spectral space (see WRMLPPA*)
      CALL REESPESM(1,1,ZSPEC,ZPSF)
      DO JSP=1,NSEFRE
        PSPSPF(JSP) = ZSPEC(NSPINDX(JSP))
      ENDDO        

      CALL FAIENC(IREP,NTRJSH,'SURF',1,'PRESSION',PSPSPF,LLT)

!     ------------------------------------------------------------------

!*       7.    CHECK THE RESULT.
!              -----------------

!     ---------------
      IF (LLTEST) THEN
!     ---------------
        CALL FACILE(IREP,NTRJSH,'SURF',1,'PRESSION',ZSPEC,LLT)
        CALL SPREORD(1,ZSPEC,PSPSPF)
        CALL SPEREESM(1,1,PSPSPF,ZREE,.FALSE.)
        DO JGL=1,NDGL
          DO JLON=1,NLOEN(JGL)
            ZPSF(JLON+NSTAGP(JGL)) = EXP(ZREE(JLON+NSTAGP(JGL)))
          ENDDO
        ENDDO
        ZAPSF=0.
        DO JGL=1,NDGL
          DO JLON=1,NLOEN(JGL)
            ZAPSF = ZAPSF + ZPSF(JLON+NSTAGP(JGL))
     &       * RW(JGL) / GM(JLON+NSTAGP(JGL))**2 / REAL(NLOEN(JGL))
          ENDDO
        ENDDO
        WRITE (NULOUT,*) '  '
        WRITE (NULOUT,'(1X,'' NEW MEAN FINAL TOT PRES 1'',f19.8)') ZZNEW
        WRITE (NULOUT,'(1X,'' NEW MEAN FINAL TOT PRES 2'',f19.8)') ZAPSF
        WRITE (NULOUT,*) '  '
!     -----
      ENDIF
!     -----

!     ------------------------------------------------------------------

!*       8.    CLOSE FILES.
!              ------------

      WRITE(NULOUT,*) ' '
      CALL FAIRME(IREP,NINISH,'UNKNOWN')
      CALL FAIRME(IREP,NTRJSH,'UNKNOWN')

!     ------------------------------------------------------------------

!*       9.    WRITE THE RESULTS ON THE ASCII FILE.
!              ------------------------------------

      WRITE(NULOUT,*) '  '
      WRITE(NULOUT,*) '  WRITE THE RESULTS ON THE ASCII FILE '

      OPEN(NTRJSH,FILE='CORMASS_ASCII',FORM='FORMATTED')

      WRITE (NTRJSH,'(1X,'' MEAN INIT. TOT PRESSURE '',f19.8)') ZAPSI
      WRITE (NTRJSH,'(1X,'' MEAN FINAL TOT PRESSURE '',f19.8)') ZAPSF

      WRITE (NTRJSH,'(1X,'' MEAN INIT. DRY PRESSURE '',f19.8)') ZAPDRYI
      WRITE (NTRJSH,'(1X,'' MEAN FINAL DRY PRESSURE '',f19.8)') ZAPDRYF

      WRITE (NTRJSH,'(1X,'' OLD MEAN FINAL TOT PRES '',f19.8)') ZAPSF
      WRITE (NTRJSH,'(1X,'' MEAN CORR. OF  DRY PRES '',f19.8)') ZAPCORM
      WRITE (NTRJSH,'(1X,'' NEW MEAN FINAL TOT PRES '',f19.8)') ZZNEW

      CLOSE(NTRJSH)

!     ------------------------------------------------------------------

      WRITE(NULOUT,*) ' '
      WRITE(NULOUT,*) '    ====================================== '
      WRITE(NULOUT,*) '    ==========  END OF CORMASS  ========== '
      WRITE(NULOUT,*) '    ====================================== '
      WRITE(NULOUT,*) ' '
      WRITE(NULOUT,*) ' '

      RETURN
      END SUBROUTINE CORMASS
