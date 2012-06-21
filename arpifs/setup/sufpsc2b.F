      SUBROUTINE SUFPSC2B


      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : LELAM    ,LMESSP
      USE YOMDIM   , ONLY : NDGL     ,NDGSAG   ,NDGENG   ,NDGUN    ,
     &            NDGUX    ,NFPPHYB  ,NFPDYNB
      USE YOMLEG   , ONLY : RLATIG
      USE YOMSC2   , ONLY : NSLBCT   ,NSLBR
      USE YOMAFN   , ONLY : CNACOT   ,CNDPAT
      USE YOMFPC   , ONLY : CFPPHY   ,NFP2DF   ,NFPPHY   ,NFPXFU   ,
     &            NFP3H    ,NFP3S    ,LTRACEFP
      USE YOMFPG   , ONLY : RFPLA    ,NFPRGPL
      USE YOMFPSC2 , ONLY : NFPBSR   ,NFPLENR  ,NFPROMAL ,NFPTBSRL
      USE YOMFPIOS , ONLY : LIOFPR   ,LIOFPW   ,LIOFPD   ,LIOFPP   ,
     &            LIOFPA
      USE YOMRFPDS , ONLY : NRFPOS
      USE YOMWFPDS , ONLY : NWFPOS
      USE YOMAFPDS , ONLY : NAFPOS
      USE YOMRFPB  , ONLY : NLENRFPBL,NSTARFPB
      USE YOMWFPB  , ONLY : NLENWFPBL,NSTAWFPB
      USE YOMDFPB  , ONLY : NLENDFPBL,NSTADFPB
      USE YOMPFPB  , ONLY : NLENPFPBL,NSTAPFPB
      USE YOMAFPB  , ONLY : NLENAFPBL,NSTAAFPB
      USE YOMFPSC2B, ONLY : NFPROF   ,NFPSORT  ,NFPSTAP  ,NFPINT
      USE YOMFPT0  , ONLY : FPTS0
      USE PTRFPB2  , ONLY : NFPVT0   ,MATS0    ,MAHS0    ,MATSI    ,
     &            MASDO    ,MADOU    ,MADOV    ,MAACT    ,MAFIS
      USE YOMPHY   , ONLY : LMPHYS
      USE YOEPHY   , ONLY : LEPHYS
      USE YEMGEO   , ONLY : EDELY
      USE YOMCST   , ONLY : RPI
      USE YOMGEM   , ONLY : NBDYSZ
      USE YOMMP    , ONLY : NFRSTLOFF

#ifdef DOC

!**** *SUFPSC2B*  - POST-PROCESSING SCAN 2 - SECOND PART -

!     PURPOSE.
!     --------
!        COMPUTE START ADRESS OF EACH ROW WITHIN EVERY INPUT/OUTPUT
!        POST-PROCESSING BUFFER ; INITIALIZE CONTROL ARRAYS ON SUB-ROWS

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPSC2B*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS
!        --------------------


!     METHOD.
!     -------
!        SEE DOCUMENTATION ABOUT FULL-POS.

!     EXTERNALS.
!     ----------
!        NONE.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        g. radnoti 95:01:23 : aladin full-pos
!        K. YESSAD (MARCH 1997):
!           - parallelisation of FULL-POS.
!        N. WEDI (SUMMER 1997): corrections of bugs in the DM code.
!        V. SARAVANE (OCT 1997): some optimisations.
!        R. El Khatib : 98-03-18 Interpolated orography not pre-computed
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)


      INTEGER, ALLOCATABLE :: ILENROW(:)
      INTEGER, ALLOCATABLE :: IGL1(:)
      INTEGER, ALLOCATABLE :: IGL2(:)
      REAL,    ALLOCATABLE :: ZGL1(:)
      REAL,    ALLOCATABLE :: ZGL2(:)
      REAL,    ALLOCATABLE :: ZLATI(:)
      INTEGER :: IFPMYBLK(NFPRGPL)

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS AND ALLOCATIONS.
!              --------------------------------------------

      IF (.NOT.LMESSP) THEN
!       IGLN,IGLX: bounds of latitudes, including all extra-polar ones.
!       IGLNN,IGLXX: bounds of latitudes, including one extra-polar latitude.
!       IGLNNN,IGLXXX: bounds of latitudes without any extra-polar latitude.
!       ISLBRN,ISLBRX: bounds of numbering of NPROMA-packets.
        IGLN=NDGSAG
        IGLX=NDGENG
        ISLBRN=NDGSAG
        ISLBRX=NSLBR
        IGLNN=0
        IGLXX=NDGL+1
        IF (LELAM) THEN
          IGLNNN=NDGUN
          IGLXXX=NDGUX
        ELSE
          IGLNNN=1
          IGLXXX=NDGL
        ENDIF

!       Allocate local arrays:
        ALLOCATE(ILENROW(ISLBRN:ISLBRX))
        ALLOCATE(IGL1(ISLBRN:ISLBRX))
        ALLOCATE(IGL2(ISLBRN:ISLBRX))
        ALLOCATE(ZGL1(ISLBRN:ISLBRX))
        ALLOCATE(ZGL2(ISLBRN:ISLBRX))
        ALLOCATE(ZLATI(IGLNN:IGLXX))
      ELSE
        ISLBRN=1
        ISLBRX=NSLBR        
      ENDIF

!     Allocate global arrays local to one processor.
      WRITE(UNIT=NULOUT,FMT='(A)') ' '
      WRITE(NULOUT,'('' ALLOCATIONS IN SUFPSC2B '')')
      WRITE(UNIT=NULOUT,FMT='(A)') ' * DM-LOCAL VARIABLES:'
      ALLOCATE(NSTARFPB(ISLBRN:ISLBRX))
      WRITE(NULOUT,9990) 'NSTARFPB  ',SIZE(NSTARFPB  ),SHAPE(NSTARFPB  )
      ALLOCATE(NSTAWFPB(ISLBRN:ISLBRX))
      WRITE(NULOUT,9990) 'NSTAWFPB  ',SIZE(NSTAWFPB  ),SHAPE(NSTAWFPB  )
      ALLOCATE(NSTADFPB(ISLBRN:ISLBRX))
      WRITE(NULOUT,9990) 'NSTADFPB  ',SIZE(NSTADFPB  ),SHAPE(NSTADFPB  )
      ALLOCATE(NSTAPFPB(ISLBRN:ISLBRX))
      WRITE(NULOUT,9990) 'NSTAPFPB  ',SIZE(NSTAPFPB  ),SHAPE(NSTAPFPB  )
      ALLOCATE(NSTAAFPB(ISLBRN:ISLBRX))
      WRITE(NULOUT,9990) 'NSTAAFPB  ',SIZE(NSTAAFPB  ),SHAPE(NSTAAFPB  )
      IF(NFPTBSRL.GT.0) THEN
        ALLOCATE(NFPROF(NFPTBSRL))
        WRITE(NULOUT,9990) 'NFPROF   ',SIZE(NFPROF   ),SHAPE(NFPROF   )
      ENDIF
      IF(NFPTBSRL*NFPROMAL.GT.0) THEN
        ALLOCATE(NFPSORT(NFPROMAL,NFPTBSRL))
        WRITE(NULOUT,9990) 'NFPSORT   ',SIZE(NFPSORT ),SHAPE(NFPSORT )
      ENDIF
      IF(ISLBRX-ISLBRN+1.GT.0) THEN
        ALLOCATE(NFPSTAP(ISLBRN:ISLBRX))
        WRITE(NULOUT,9990) 'NFPSTAP   ',SIZE(NFPSTAP ),SHAPE(NFPSTAP )
      ENDIF
      IF(NFPTBSRL.GT.0) THEN
        ALLOCATE(NFPINT(2,NFPTBSRL))
        WRITE(NULOUT,9990) 'NFPINT   ',SIZE(NFPINT   ),SHAPE(NFPINT   )
      ENDIF

!     ------------------------------------------------------------------

!*       2. COMPUTE START ADRESS OF EACH ROW WITHIN INPUT/OUTPUT BUFFERS
!           ------------------------------------------------------------

      NSTARFPB(ISLBRN)=1
      NSTAWFPB(ISLBRN)=1
      NSTADFPB(ISLBRN)=1
      NSTAPFPB(ISLBRN)=1
      NSTAAFPB(ISLBRN)=1
      DO JSLBR=ISLBRN+1,ISLBRX
        NSTARFPB(JSLBR)=NSTARFPB(JSLBR-1)+NFPBSR(JSLBR-1)*NFPROMAL*
     &   NRFPOS
        NSTAWFPB(JSLBR)=NSTAWFPB(JSLBR-1)+NFPBSR(JSLBR-1)*NFPROMAL*
     &   NWFPOS
        NSTADFPB(JSLBR)=NSTADFPB(JSLBR-1)+NFPBSR(JSLBR-1)*NFPROMAL*
     &   NFPDYNB
        NSTAPFPB(JSLBR)=NSTAPFPB(JSLBR-1)+NFPBSR(JSLBR-1)*NFPROMAL*
     &   NFPPHYB
        NSTAAFPB(JSLBR)=NSTAAFPB(JSLBR-1)+NFPBSR(JSLBR-1)*NFPROMAL*
     &   NAFPOS
      ENDDO

!     ------------------------------------------------------------------

!*       3.  INITIALIZE LENGTH OF EACH POST-PROCESSING BUFFER
!            ------------------------------------------------

      IF (LIOFPR) THEN
        NLENRFPBL=0
        ILENRFPBL=NRFPOS*NFPROMAL
      ELSE
        NLENRFPBL=NRFPOS*NFPROMAL*NFPTBSRL
        ILENRFPBL=NRFPOS*NFPROMAL*NFPTBSRL
      ENDIF
      IF (LIOFPW) THEN
        NLENWFPBL=0
        ILENWFPBL=NWFPOS*NFPROMAL
      ELSE
        NLENWFPBL=NWFPOS*NFPROMAL*NFPTBSRL
        ILENWFPBL=NWFPOS*NFPROMAL*NFPTBSRL
      ENDIF
      IF (LIOFPD) THEN
        NLENDFPBL=0
        ILENDFPBL=NFPDYNB*NFPROMAL
      ELSE
        NLENDFPBL=NFPDYNB*NFPROMAL*NFPTBSRL
        ILENDFPBL=NFPDYNB*NFPROMAL*NFPTBSRL
      ENDIF
      IF (LIOFPP) THEN
        NLENPFPBL=0
        ILENPFPBL=NFPPHYB*NFPROMAL
      ELSE
        NLENPFPBL=NFPPHYB*NFPROMAL*NFPTBSRL
        ILENPFPBL=NFPPHYB*NFPROMAL*NFPTBSRL
      ENDIF
      IF (LIOFPA) THEN
        NLENAFPBL=0
!        currently useless ILENAFPBL=NAFPOS*NFPROMAL
      ELSE
        NLENAFPBL=NAFPOS*NFPROMAL*NFPTBSRL
!        currently useless ILENAFPBL=NAFPOS*NFPROMAL*NFPTBSRL
      ENDIF

      IF (NFPTBSRL.EQ.0) THEN
        ZLOST=0.
      ELSE
        ZLOST=REAL(NFPROMAL*NFPTBSRL-NFPRGPL)/REAL(NFPROMAL*NFPTBSRL)
      ENDIF
      IMEMLOST=NINT(REAL(MAX(ILENDFPBL,ILENPFPBL)
     &         +ILENRFPBL+ILENWFPBL)*ZLOST)

!     ------------------------------------------------------------------

!*       4.  INITIALIZE CONTROL ARRAYS ON SUB-ROWS
!            -------------------------------------

!*       4.1  START POINTER

      NFPSTAP(ISLBRN)=0
      DO JSLBR=ISLBRN+1,ISLBRX
        NFPSTAP(JSLBR)=NFPSTAP(JSLBR-1)+NFPBSR(JSLBR-1)
      ENDDO

!*       4.2  DEPTH OF WORK

      DO JSLBR=ISLBRN,ISLBRX
        DO JBSR=1,NFPBSR(JSLBR)
          IFPCT=NFPSTAP(JSLBR)+JBSR
          NFPROF(IFPCT)=
     &     MIN(NFPROMAL*JBSR,NFPLENR(JSLBR))-NFPROMAL*(JBSR-1)
        ENDDO
      ENDDO

!*       4.3  INTERLACEMENT


!*       4.3.1  VARIOUS PREINITIALIZATIONS

      IF( .NOT.LMESSP ) THEN
        DO JSLBR=ISLBRN,ISLBRX
          ILENROW(JSLBR)=0
        ENDDO
      ENDIF

      DO JJPCT=1,NFPTBSRL
        DO JFP=1,NFPROMAL
          NFPSORT(JFP,JJPCT)=-999
        ENDDO
      ENDDO

      DO JJPCT=1,NFPTBSRL
        NFPINT(1,JJPCT)=0
        NFPINT(2,JJPCT)=0
      ENDDO

!*       4.3.2  12-POINTS INTERPOLATION


      IF( .NOT.LMESSP ) THEN

        DO JSLBR=ISLBRN,ISLBRX
          IGL1(JSLBR)=MAX(IGLNNN,NSLBCT(1,JSLBR))
          IGL2(JSLBR)=MIN(IGLXXX,NSLBCT(2,JSLBR))
        ENDDO

        DO JSLBR=ISLBRN,ISLBRX
          IF (IGL2(JSLBR).EQ.IGLXXX) THEN
            IGL2(JSLBR)=IGLXXX+1
          ENDIF
          IGL1(JSLBR)=IGL1(JSLBR)-1
        ENDDO

        IF (LELAM) THEN
          DO JSLBR=ISLBRN,ISLBRX
            ZGL1(JSLBR)=EDELY*REAL(IGL1(JSLBR)-IGLNNN)
            ZGL2(JSLBR)=EDELY*REAL(IGL2(JSLBR)-IGLNNN)
          ENDDO
        ELSE
          DO JGL=IGLNNN,IGLXXX
            ZLATI(JGL)=RLATIG(NFRSTLOFF+JGL)
          ENDDO

          ZLATI(0)=RPI-RLATIG(1)
          ZLATI(NDGL+1)=-RPI-RLATIG(NDGL)
          
          DO JSLBR=ISLBRN,ISLBRX
            ZGL1(JSLBR)=ZLATI(IGL1(JSLBR))
            ZGL2(JSLBR)=ZLATI(IGL2(JSLBR))
          ENDDO
        ENDIF

        IFPMYBLK=-999
        DO JSLBR=ISLBRN,ISLBRX
          DO JJP=1,NFPRGPL
            IF (IFPMYBLK(JJP).EQ.-999) THEN
              INCR=NSLBCT(3,JSLBR)
     &         *NINT(MAX(0.,SIGN(1.,(ZGL1(JSLBR)-RFPLA(JJP))
     &         *(RFPLA(JJP)-ZGL2(JSLBR)))))
              IF (INCR.EQ.1) THEN
                ILENROW(JSLBR)=ILENROW(JSLBR)+INCR
                IFPMYBLK(JJP)=JSLBR
                ISBR=(ILENROW(JSLBR)-1)/NFPROMAL+1
                IRANGE=ILENROW(JSLBR)-(ISBR-1)*NFPROMAL
                NFPSORT(IRANGE,NFPSTAP(JSLBR)+ISBR)=JJP
              ENDIF
            ENDIF
          ENDDO
        ENDDO

!       Deallocate local arrays:
        DEALLOCATE(ILENROW)
        DEALLOCATE(IGL1)
        DEALLOCATE(IGL2)
        DEALLOCATE(ZGL1)
        DEALLOCATE(ZGL2)
        DEALLOCATE(ZLATI)

      ELSE

        IPOINT=0
        DO JSLBR=ISLBRN,ISLBRX
          DO JBSR=1,NFPBSR(JSLBR)
            IFPTR=NFPSTAP(JSLBR)+JBSR
            IST=1
            IEND=NFPROF(IFPTR)
            DO JFP=IST,IEND         
              IPOINT=IPOINT+1
              NFPSORT(JFP,IFPTR)=IPOINT
            ENDDO
          ENDDO
        ENDDO
        
      ENDIF

!     ------------------------------------------------------------------

!*       5.  MANAGEMENT OF FULL-POS BUFFER 2
!            -------------------------------

      NFPVT0=0
      MATS0=-999
      MAHS0=-999
      MATSI=-999
      MASDO=-999
      MADOU=-999
      MADOV=-999
      MAACT=-999
      MAFIS=-999
!     ****** simplified computation of NFPVT0 ***********
      IF (NFP3H.GT.0.OR.NFP3S.GT.0.OR.
     &    NFP2DF.GT.0.OR.NFPPHY.GT.0.OR.NFPXFU.GT.0) THEN
        NFPVT0=NFPVT0+1
        MATS0=NFPVT0
        NFPVT0=NFPVT0+1
        MATSI=NFPVT0
        NFPVT0=NFPVT0+1
        MAFIS=NFPVT0
      ENDIF
      IF (NFPPHY.GT.0.OR.NFPXFU.GT.0) THEN
        NFPVT0=NFPVT0+1
        MAHS0=NFPVT0
      ENDIF
      DO JFLD=1,NFPPHY
        IF (CFPPHY(JFLD).EQ.CNDPAT.OR.CFPPHY(JFLD).EQ.CNACOT) THEN
          NFPVT0=NFPVT0+1
          MASDO=NFPVT0
          NFPVT0=NFPVT0+1
          MADOU=NFPVT0
          NFPVT0=NFPVT0+1
          MADOV=NFPVT0
          NFPVT0=NFPVT0+1
          MAACT=NFPVT0
          EXIT
        ENDIF
      ENDDO  

      IF (NFPVT0.GT.0.AND..NOT.(LMPHYS.OR.LEPHYS)) THEN
        WRITE(UNIT=NULOUT,FMT='(A)') ' * DM-GLOBAL VARIABLE:'
        ALLOCATE(FPTS0(NBDYSZ))
        WRITE(NULOUT,9990) 'FPTS0   ',SIZE(FPTS0   ),SHAPE(FPTS0   )
      ENDIF

!     ------------------------------------------------------------------

!*       6.  PRINT OUT FINAL VALUES
!            ----------------------

      WRITE(UNIT=NULOUT,FMT='(A)') ' '
      WRITE(NULOUT,'('' SUFPSC2B PRINTS OUT'')')

      WRITE(UNIT=NULOUT,FMT='(A)') ' '
      WRITE(NULOUT,'('' COMMON PTRFPB2 '')')
      WRITE(UNIT=NULOUT,FMT='(A)') ' * DM-GLOBAL VARIABLES:'
      WRITE(NULOUT,'('' NFPVT0 = '',I2
     &   ,'' MATS0 = '',I4,'' MAHS0 = '',I4,'' MATSI = '',I4
     &   ,'' MASDO = '',I4,'' MADOU = '',I4,'' MADOV = '',I4
     &   ,'' MAACT = '',I4,'' MAFIS = '',I4
     &   )') NFPVT0,MATS0,MAHS0,MATSI,MASDO,MADOU,MADOV,MAACT,MAFIS

      WRITE(UNIT=NULOUT,FMT='(A)') ' '
      WRITE(NULOUT,'('' COMMON YOMFPSC2B '')')
      WRITE(UNIT=NULOUT,FMT='(A)') ' * DM-LOCAL VARIABLES:'
      WRITE(NULOUT,'('' (JGL NFPSTAP) '')')
      WRITE(NULOUT,'(12(1X,''('',I4,I4,'')''))')
     &   (JSLBR,NFPSTAP(JSLBR),JSLBR=ISLBRN,ISLBRX)
      WRITE(NULOUT,'('' (IFPCT NFPINT(1,.) NFPINT(2,.) NFPROF(.)) '')')
      WRITE(NULOUT,'(5(1X,''('',I4,3I6,'')''))')
     &   (IFPCT,NFPINT(1,IFPCT),NFPINT(2,IFPCT),NFPROF(IFPCT),
     &   IFPCT=1,NFPTBSRL)
      IF (LTRACEFP) THEN
        DO JFPCT=1,NFPTBSRL
          WRITE(NULOUT,'('' JFP NFPSORT(JFP,'',I4,'')'')') JFPCT
          WRITE(NULOUT,'(18I7)') (JFP,NFPSORT(JFP,JFPCT),JFP=1,NFPROMAL)
        ENDDO
      ENDIF

      WRITE(UNIT=NULOUT,FMT='(A)') ' '
      WRITE(NULOUT,'('' OTHER VARIABLES IN SUFPSC2B '')')
      WRITE(UNIT=NULOUT,FMT='(A)') ' * DM-LOCAL VARIABLES:'
      WRITE(NULOUT,'('' NLENRFPBL = '',I8,'' NLENWFPBL = '',I8,
     &               '' NLENDFPBL = '',I8,'' NLENPFPBL = '',I8)')
     &   NLENRFPBL,NLENWFPBL,NLENDFPBL,NLENPFPBL
      WRITE(NULOUT,'('' TOTAL MEMORY LOST IN WORDS = '',I8)')IMEMLOST
      WRITE(NULOUT,'(
     &  '' (JGL NSTARFPB NSTAWFPB NSTADFPB NSTAPFPB )''
     &  )')
      DO JSLBR=ISLBRN,ISLBRX
        WRITE(NULOUT,'(I4,4I9)') JSLBR,NSTARFPB(JSLBR),NSTAWFPB(JSLBR),
     &   NSTADFPB(JSLBR),NSTAPFPB(JSLBR)
      ENDDO

! ---------------------------------------------------------------------
 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)     

      RETURN
      END SUBROUTINE SUFPSC2B
