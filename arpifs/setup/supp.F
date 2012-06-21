      SUBROUTINE SUPP(CDPATH)

!**** *SUPP*   - Routine to initialize post-processing commons

!     Purpose.
!     --------
!           Initialize post-processing control common YOMPPC and
!           working common YOMPPW.
!**   Interface.
!     ----------
!        *CALL* *SUPP(CDPATH)

!        Explicit arguments :   CDPATH - CHARACTER VARIABLE
!        --------------------   CONTAINING PATH NAME OF NAMELIST FILE
!                               IF CDPATH=' ', FILE NULNAM IS READ


!        Implicit arguments :
!        --------------------
!        Common YOMPPC and YOMPPW

!     Method.
!     -------
!        See documentation

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 89-01-19
!        Introduction of modern dyn. met. post-pro, C. Perriard, A. Joly, 92
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        Modified by D.Dent       : 93-10-27 PP directory listing and
!                                   alternative namelist file
!        Modified by C.Temperton    94-05-18 Spectral RT option      
!        Modified by M.Hamrud     : 94-11-01 Remove "modern" p.p.
!                                   add p.p. of extra 3-D fields,cleaning
!        Modified by A. Untch     : 96-03 grid-point prognostic ozone
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : CTYPE    ,CNPPATH  ,CFDIRLST ,NPROC    ,
     &            LSPRT
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NFLEVG   ,NF3D     ,LSPQ
      USE YOMLUN   , ONLY : NULOUT   ,NULNAM   ,NPPPSH
      USE YOMCST   , ONLY : ROMEGA   ,RA       ,RG
      USE YOMPPC   , ONLY : JPO3DSP  ,JPOPLEV  ,JPO2DGG  ,JPO3DSPM ,
     &            JPO3DGG  ,JPOGGLEV ,M3DSPP   ,MPLEV    ,M2DGGP   ,
     &            M3DSPM   ,M2DGGPL  ,MGGLEV   ,M3DGGP   ,M3DGGM   ,
     &            M3DGGEX  ,NO3DSP   ,NOPLEV   ,NO2DGG   ,NO3DSPM  ,
     &            NO2DGGL  ,NO3DGGP  ,NOGGLEV  ,NO3DGGM  ,NO3DGGEX ,
     &            LRPLP    ,LRMLP    ,LRSUP    ,LMSLP    ,LMOVIE   ,
     &            LMOVPH   ,LOPPCNT  ,LRSACC
      USE YOMPPW   , ONLY : XPLEV    ,NFPP3E   ,NG3D1P   ,NFMP3E   ,
     &            NG3D1M
      USE YOMANGM  , ONLY : RXPS     ,RX3PS    ,RXUV     ,RX3UV    ,
     &            X1APNH   ,X2APNH   ,X3APNH   ,X1BPNH   ,X2BPNH   ,
     &            X3BPNH   ,X1APSH   ,X2APSH   ,X3APSH   ,X1BPSH   ,
     &            X2BPSH   ,X3BPSH   ,XSP
      USE YOMGRB   , ONLY : NGRBBV   ,NGRBZ    ,NGRBT    ,NGRBQ    ,
     &            NGRBW    ,NGRBTCW  ,NGRBTCWV ,NGRBVO   ,NGRBSTL1 ,
     &            NGRBSWL1 ,NGRBSD   ,NGRBLSP  ,NGRBCP   ,NGRBSF   ,
     &            NGRBBLD  ,NGRBSSHF ,NGRBSLHF ,NGRBMSL  ,NGRBLNSP ,
     &            NGRBD    ,NGRBR    ,NGRBTCC  ,NGRB10U  ,NGRB10V  ,
     &            NGRB2T   ,NGRB2D   ,NGRBSSRD ,NGRBSTL2 ,NGRBSWL2 ,
     &            NGRBSR   ,NGRBAL   ,NGRBSTRD ,NGRBSSR  ,NGRBSTR  ,
     &            NGRBTSR  ,NGRBTTR  ,NGRBEWSS ,NGRBNSSS ,NGRBE    ,
     &            NGRBSTL3 ,NGRBSWL3 ,NGRBCCC  ,NGRBLCC  ,NGRBMCC  ,
     &            NGRBHCC  ,NGRBLGWS ,NGRBMGWS ,NGRBGWD  ,NGRBSRC  ,
     &            NGRBMX2T ,NGRBMN2T ,NGRBRO   ,NGRBTCO3 ,NGRBIEWS ,
     &            NGRBINSS ,NGRBISHF ,NGRBIE   ,NGRBASQ  ,NGRBSKT  ,
     &            NGRBSTL4 ,NGRBSWL4 ,NGRBFAL  ,NGRBFSR  ,NGRBFLSR
      USE YOMMP    , ONLY : NSTROUT  ,NOUTTYPE
      USE YOMIO    , ONLY : NPPBUFLEN,NPPFILES ,NPPBUF   ,NPPBUFL  ,
     &            NPPBUFH  ,NPPBUFS  ,NPPBUF2  ,NPPBUFA  ,NPPBUFWRI,
     &            RPPBUFWRT,RPPBUFWAT,CPPLFN   ,NPPOUTTYPE

      IMPLICIT LOGICAL(L)
      CHARACTER *(*) CDPATH
      DATA LLFIRST/.TRUE./
#include "namppc.h"

!      ----------------------------------------------------------------

!*       1.    Set default values of control parameters.
!              -----------------------------------------


!        1.1 Set implicit default values

      LRPLP  = .TRUE.
      LRMLP  = .TRUE.
      LRSUP  = .TRUE.
      LRSACC = .FALSE.
      LMSLP  = .FALSE.
      LMOVIE = .FALSE.
      LMOVPH = .FALSE.
      DO J=1,JPO3DSP
        M3DSPP(J) = 0
      ENDDO
      DO J=1,JPO2DGG
        M2DGGP(J) = 0
      ENDDO
      DO J=1,JPO3DSPM
        M3DSPM(J) = 0
      ENDDO
      DO J=1,JPO3DGG
        M3DGGP(J)  = 0
        M3DGGM(J)  = 0
        M3DGGEX(J) = 0
      ENDDO

      IF(CTYPE.EQ.'3v'.OR.CTYPE.EQ.'4v') THEN
        LMSLP = .TRUE.
      ENDIF

      IO3DSP=0
      IO3DSP=IO3DSP+1
      M3DSPP(IO3DSP) = NGRBZ
      IO3DSP=IO3DSP+1
      M3DSPP(IO3DSP) = NGRBT
      IF( LSPQ )THEN
        IO3DSP=IO3DSP+1
        M3DSPP(IO3DSP) = NGRBQ
      ENDIF
      IO3DSP=IO3DSP+1
      M3DSPP(IO3DSP) = NGRBW
      IO3DSP=IO3DSP+1
      M3DSPP(IO3DSP) = NGRBVO
      IO3DSP=IO3DSP+1
      M3DSPP(IO3DSP) = NGRBD
      IO3DSP=IO3DSP+1
      M3DSPP(IO3DSP) = NGRBR
      NO3DSP = IO3DSP

      NO2DGG = 46
      M2DGGP(1)  = NGRBBV
      M2DGGP(2)  = NGRBSTL1
      M2DGGP(3)  = NGRBSWL1
      M2DGGP(4)  = NGRBSD
      M2DGGP(5)  = NGRBLSP
      M2DGGP(6)  = NGRBCP
      M2DGGP(7)  = NGRBSF
      M2DGGP(8)  = NGRBBLD
      M2DGGP(9)  = NGRBSSHF
      M2DGGP(10) = NGRBSLHF
      M2DGGP(11) = NGRBMSL
      M2DGGP(12) = NGRBTCC
      M2DGGP(13) = NGRB10U
      M2DGGP(14) = NGRB10V
      M2DGGP(15) = NGRB2T
      M2DGGP(16) = NGRB2D
      M2DGGP(17) = NGRBSTL2
      M2DGGP(18) = NGRBSWL2
      M2DGGP(19) = NGRBSR
      M2DGGP(20) = NGRBAL
      M2DGGP(21) = NGRBSSR
      M2DGGP(22) = NGRBSTR
      M2DGGP(23) = NGRBTSR
      M2DGGP(24) = NGRBTTR
      M2DGGP(25) = NGRBEWSS
      M2DGGP(26) = NGRBNSSS
      M2DGGP(27) = NGRBE
      M2DGGP(28) = NGRBSTL3
      M2DGGP(29) = NGRBSWL3
      M2DGGP(30) = NGRBCCC
      M2DGGP(31) = NGRBLCC
      M2DGGP(32) = NGRBMCC
      M2DGGP(33) = NGRBHCC
      M2DGGP(34) = NGRBLGWS
      M2DGGP(35) = NGRBMGWS
      M2DGGP(36) = NGRBGWD
      M2DGGP(37) = NGRBSRC
      M2DGGP(38) = NGRBMX2T
      M2DGGP(39) = NGRBMN2T
      M2DGGP(40) = NGRBRO
      M2DGGP(41) = NGRBASQ
      M2DGGP(42) = NGRBSKT
      M2DGGP(43) = NGRBSTL4
      M2DGGP(44) = NGRBSWL4
      M2DGGP(45) = NGRBSSRD
      M2DGGP(46) = NGRBSTRD

      IO3DSPM=0
      IO3DSPM=IO3DSPM+1
      M3DSPM(IO3DSPM) = NGRBT
      IF( LSPQ )THEN
        IO3DSPM=IO3DSPM+1
        M3DSPM(IO3DSPM) = NGRBQ
      ENDIF
      IO3DSPM=IO3DSPM+1
      M3DSPM(IO3DSPM) = NGRBVO
      IO3DSPM=IO3DSPM+1
      M3DSPM(IO3DSPM) = NGRBD
      IO3DSPM=IO3DSPM+1
      M3DSPM(IO3DSPM) = NGRBW
      IO3DSPM=IO3DSPM+1
      M3DSPM(IO3DSPM) = NGRBLNSP
      IO3DSPM=IO3DSPM+1
      M3DSPM(IO3DSPM) = NGRBZ
      NO3DSPM = IO3DSPM
      

      NO3DGGP  = 0
      NO3DGGM  = 0
      NO3DGGEX = 0

      DO J=1,JPOPLEV
        MPLEV(J)=0
      ENDDO

      NOPLEV = 15
      MPLEV(1)  = 100000
      MPLEV(2)  =  92500
      MPLEV(3)  =  85000
      MPLEV(4)  =  70000
      MPLEV(5)  =  50000
      MPLEV(6)  =  40000
      MPLEV(7)  =  30000
      MPLEV(8)  =  25000
      MPLEV(9)  =  20000
      MPLEV(10) =  15000
      MPLEV(11) =  10000
      MPLEV(12) =   7000
      MPLEV(13) =   5000
      MPLEV(14) =   3000
      MPLEV(15) =   1000

      DO J=1,JPOGGLEV
        MGGLEV(J) = 0
      ENDDO
      NOGGLEV = NFLEVG
      DO J=1,NOGGLEV
        MGGLEV(J) = J
      ENDDO

!        1.2 Modify default values according to LECMWF


      IF (LECMWF) THEN
      ELSE
        LMSLP =.TRUE.
        NO2DGG=11
        M2DGGP(1) =170
        M2DGGP(2) =171
        M2DGGP(3) =139
        M2DGGP(4) =140
        M2DGGP(5) =141
        M2DGGP(6) =173
        M2DGGP(7) =174
        M2DGGP(8) =17
        M2DGGP(9) =200
        M2DGGP(10)=172
        M2DGGP(11)=199
      ENDIF

!      ----------------------------------------------------------------

!*       2.    Modifies default values.
!              ------------------------


!        2.1   Check for PP listing file

      IF(CDPATH.EQ.' ') THEN
        IF(CNPPATH.NE.' ') THEN
          IF(CFDIRLST.EQ.' ') THEN
            CFDIRLST = 'dirlst'
          ENDIF
          INQUIRE(FILE=CFDIRLST,EXIST=LLEXIST)
          IF(.NOT.LLEXIST) THEN
            IBL = INDEX(CNPPATH,' ') -1
            IF(IBL.EQ.0) IBL = 120
            IC=ISHELL('/bin/ls '//CNPPATH(1:IBL)//'/* > '//CFDIRLST)
          ENDIF
          LOPPCNT = .TRUE.
        ELSEIF(CFDIRLST.NE.' ') THEN
          INQUIRE(FILE=CFDIRLST,EXIST=LLEXIST)
          IF(.NOT.LLEXIST) THEN
            WRITE(UNIT=NULOUT,
     &       FMT='(''THE FILE '',A,
     &       '' DOES NOT EXIST AND CNPPATH HAS NOT BEEN SUPPLIED'')')
     &       CFDIRLST
            CALL ABOR1(' SUPP')
          ENDIF
          LOPPCNT = .TRUE.
        ELSE
          CALL POSNAM(NULNAM,'NAMPPC')
          READ(NULNAM,NAMPPC)
          LOPPCNT = .FALSE.
        ENDIF
      ELSE
!        CDPATH has been supplied
        CLOSE(NULNAM)
        OPEN(NULNAM,FILE=CDPATH)
        READ(NULNAM,NAMPPC)
        CLOSE(NULNAM)
      ENDIF

      IF(NFLEVG.EQ.1) THEN
        LRPLP  = .FALSE.
        NOPLEV = 1
      ENDIF
      IF(LRPLP.AND.NOPLEV.GT.NFLEVG) THEN
        WRITE(NULOUT,'('' NOPLEV MUST NOT BE GREATER THAN NFLEVG !'')')
        CALL ABOR1('SUPP: ABOR1 CALLED')
      ENDIF
      IF(NO2DGG.EQ.0) THEN
        LRSUP = .FALSE.
      ENDIF

!      -----------------------------------------------------------

!*       3.    Print final values.
!              -------------------

      WRITE(NULOUT,'('' NAMELIST NAMPPC '')')
      WRITE(NULOUT,'(''LRPLP ='',L2,'' NO3DSP  ='',I4,'' NOPLEV ='',I4,
     &  '' NOGGLEV ='',I4,'' NO3DGGM ='',I4,'' NO3DGGEX ='',I4)')
     &  LRPLP, NO3DSP, NOPLEV, NOGGLEV, NO3DGGM, NO3DGGEX
      WRITE(NULOUT,'(''M3DSPP '')')
      WRITE(NULOUT,'(24(1X,I4))') M3DSPP(1:NO3DSP)
      WRITE(NULOUT,'(''MPLEV '')')
      WRITE(NULOUT,'(16(1X,I6))') MPLEV(1:NOPLEV)
      WRITE(NULOUT,'(''LMSLP ='',L2,'' LMOVIE  ='',L2,'' LMOVPH ='',L2,
     &  '' NO2DGG ='',I4,'' LRMLP  ='',L2,'' LRSUP ='',L2,
     &  '' NO3DSPM ='',I4)')
     &  LMSLP, LMOVIE, LMOVPH, NO2DGG, LRMLP, LRSUP, NO3DSPM
      WRITE(NULOUT,'(''M2DGGP '')')
      WRITE(NULOUT,'(24(1X,I4))') M2DGGP(1:NO2DGG)
      WRITE(NULOUT,'(''M3DSPM '')')
      WRITE(NULOUT,'(24(1X,I4))') M3DSPM(1:NO3DSPM)
      WRITE(NULOUT,'(''MGGLEV '')')
      WRITE(NULOUT,'(24(1X,I4))') MGGLEV(1:NOGGLEV)
      WRITE(NULOUT,'(''M3DGGM '')')
      WRITE(NULOUT,'(24(1X,I4))') M3DGGM(1:NO3DGGM)
      WRITE(NULOUT,'(''M3DGGEX '')')
      WRITE(NULOUT,'(24(1X,I4))') M3DGGEX(1:NO3DGGEX)

      IF (LMOVIE) THEN
        WRITE (NULOUT,*) 'GRID-POINT POST PROCESSING WILL BE WRITTEN',
     &   ' ON UNIT ',NPPPSH,' WITH NDLON=',NDLON,
     &   ' AND NDGL=',NDGL
      ENDIF

!     ------------------------------------------------------------------


!*       4.    Compute parameters used by post-processing.
!              --------------------------------------------


!*       4.1   Misc.

      DO J=1,NOPLEV
        XPLEV(J) = REAL(MPLEV(J))
      ENDDO
!*       4.2   Related to "non-standard" fields.

      NFPP3E = 0
      IF (LRPLP) THEN
        DO J=1,NO3DSP
          IF(M3DSPP(J).EQ.NGRBZ) NFPP3E = NFPP3E+1
          IF(M3DSPP(J).EQ.NGRBW) NFPP3E = NFPP3E+1
          IF(M3DSPP(J).EQ.NGRBR) NFPP3E = NFPP3E+1
        ENDDO
      ENDIF
      NFMP3E = 0
      IF (LRMLP) THEN
        DO J=1,NO3DSPM
          IF(M3DSPM(J).EQ.NGRBW.AND.LECMWF) NFMP3E = NFMP3E+1
          IF(M3DSPM(J).EQ.NGRBT.AND.LSPRT ) NFMP3E = NFMP3E+1
        ENDDO
      ENDIF
      NG3D1P = NF3D+NFPP3E
      NG3D1M = NF3D+NFMP3E

!*       4.3   SPLIT SURFACE FIELDS INTO FIELDS WRITTEN
!              BEFORE OR AFTER CALLING PHYSICS
      ILAGO  = 0
      INLAGO = 0
      DO J=1,NO2DGG
        IPAR = M2DGGP(J)
        IF((IPAR.EQ.NGRBTCC ).OR.(IPAR.EQ.NGRB10U ).OR.
     &   (IPAR.EQ.NGRB10V ).OR.(IPAR.EQ.NGRB2T  ).OR.
     &   (IPAR.EQ.NGRB2D  ).OR.(IPAR.EQ.NGRBCCC ).OR.
     &   (IPAR.EQ.NGRBLCC ).OR.(IPAR.EQ.NGRBMCC ).OR.
     &   (IPAR.EQ.NGRBHCC ).OR.
     &   (IPAR.EQ.NGRBIEWS).OR.(IPAR.EQ.NGRBINSS).OR.
     &   (IPAR.EQ.NGRBISHF).OR.(IPAR.EQ.NGRBIE  ).OR.
     &   (IPAR.EQ.NGRBBV  ).OR.(IPAR.EQ.NGRBFAL ).OR.
     &   (IPAR.EQ.NGRBMSL ).OR.(IPAR.EQ.NGRBFSR ).OR.
     &   (IPAR.EQ.NGRBFLSR).OR.(IPAR.EQ.NGRBTCW ).OR.
     &   (IPAR.EQ.NGRBTCWV).OR.(IPAR.EQ.NGRBTCO3))    THEN
          ILAGO = ILAGO+1
          M2DGGPL(ILAGO) = IPAR
        ELSE
          INLAGO = INLAGO+1
          M2DGGP(INLAGO) = IPAR
        ENDIF
      ENDDO
      NO2DGG  = INLAGO
      NO2DGGL = ILAGO
      IF(NO2DGG.NE.0) THEN
        WRITE(NULOUT,'('' THE FOLLOWING '',I3,'' SURFACE FIELDS'',
     &   '' WILL BE WRITTEN OUT AT BEGINNING OF TIME-STEP'')')NO2DGG
        WRITE(NULOUT,'(20(1X,I3))') (M2DGGP(J),J=1,NO2DGG)
      ENDIF
      IF(NO2DGGL.NE.0) THEN
        WRITE(NULOUT,'('' THE FOLLOWING '',I3,'' SURFACE FIELDS'',
     &   '' WILL BE WRITTEN OUT AT END OF TIME-STEP'')')NO2DGGL
        WRITE(NULOUT,'(20(1X,I3))') (M2DGGPL(J),J=1,NO2DGGL)
      ENDIF

!*       4.4   ANGULAR MOMENTUM
      ZC    = 7.04E+37
      ZCMA  = 0.00333
      RXPS  = -(RA**4/(ZC*ZCMA*RG))
      RXUV  = -((RA**3*1.43)/(ZC*ZCMA*RG*ROMEGA))
      RX3PS = ((RA**4*0.7)/(ZC*RG))
      RX3UV = (RA**3/(ZC*RG*ROMEGA))
      X1APNH = 0.0
      X2APNH = 0.0
      X3APNH = 0.0
      X1BPNH = 0.0
      X2BPNH = 0.0
      X3BPNH = 0.0
      X1APSH = 0.0
      X2APSH = 0.0
      X3APSH = 0.0
      X1BPSH = 0.0
      X2BPSH = 0.0
      X3BPSH = 0.0
      XSP    = 0.0


!     Initialise PP I/O data structures

!     DETERMINE MAX NUMBER OF POST PROCESSING FILES

      IF(LLFIRST) THEN

      IPPFILES=0
!     ICMSH
      IF( NO3DSPM.GT.0 ) IPPFILES=IPPFILES+1
!     ICMGG
      IF( NO2DGG.GT.0 .OR. NO2DGGL.GT.0 .OR.
     &    NO3DGGM.GT.0 .OR. NO3DGGEX.GT.0 ) IPPFILES=IPPFILES+1
!     ICMPL
      IF( NO3DSP.GT.0 ) IPPFILES=IPPFILES+1
      NPPFILES=MAX(IPPFILES,NPPFILES)
      WRITE(NULOUT,'("NPPFILES=",I1," NPPBUFLEN=",I8)')NPPFILES,
     &  NPPBUFLEN

!     DETERMINE NUMBER OF BUFFERS PER FILE
!     FDB=NONE, ASYNC=2, REST=1

      IF( NOUTTYPE.EQ.2 )THEN
        IBUF2=0
      ELSEIF( NOUTTYPE.EQ.5 .OR. NOUTTYPE.EQ.6 )THEN
        IBUF2=2
      ELSE
        IBUF2=1
      ENDIF

!     ALLOCATE PP I/O DATA STRUCTURES AND INITIALISE

      IF (ALLOCATED(NPPBUF)) DEALLOCATE(NPPBUF)
      ALLOCATE(NPPBUF(NPPBUFLEN,IBUF2,NPPFILES))

      IF (ALLOCATED(CPPLFN)) DEALLOCATE(CPPLFN)
      ALLOCATE(CPPLFN(NPPFILES))

      IF (ALLOCATED(NPPOUTTYPE)) DEALLOCATE(NPPOUTTYPE)
      ALLOCATE(NPPOUTTYPE(NPPFILES))

      IF (ALLOCATED(NPPBUFL)) DEALLOCATE(NPPBUFL)
      ALLOCATE(NPPBUFL(NPPFILES))

      IF (ALLOCATED(NPPBUFH)) DEALLOCATE(NPPBUFH)
      ALLOCATE(NPPBUFH(NPPFILES))

      IF (ALLOCATED(NPPBUFS)) DEALLOCATE(NPPBUFS)
      ALLOCATE(NPPBUFS(NPPFILES))

      IF (ALLOCATED(NPPBUF2)) DEALLOCATE(NPPBUF2)
      ALLOCATE(NPPBUF2(NPPFILES))

      IF (ALLOCATED(NPPBUFA)) DEALLOCATE(NPPBUFA)
      ALLOCATE(NPPBUFA(2,IBUF2,NPPFILES))

      IF (ALLOCATED(NPPBUFWRI)) DEALLOCATE(NPPBUFWRI)
      ALLOCATE(NPPBUFWRI(NPPFILES))

      IF (ALLOCATED(RPPBUFWRT)) DEALLOCATE(RPPBUFWRT)
      ALLOCATE(RPPBUFWRT(NPPFILES))

      IF (ALLOCATED(RPPBUFWAT)) DEALLOCATE(RPPBUFWAT)
      ALLOCATE(RPPBUFWAT(NPPFILES))

      CPPLFN(:)=""
      NPPOUTTYPE(:)=0
      NPPBUFL(:)=0
      NPPBUFH(:)=0
      NPPBUFS(:)=0
      NPPBUF2(:)=0
      NPPBUFA(:,:,:)=0
      NPPBUFWRI(:)=0
      RPPBUFWRT(:)=0.
      RPPBUFWAT(:)=0.

!     UPDATE NSTROUT DEPENDING ON NOUTTYPE

      IF( NOUTTYPE.EQ.1 )THEN
        NSTROUT=1
      ELSEIF( NOUTTYPE.GE.2 .AND. NOUTTYPE.LE.6 )THEN
        NSTROUT = MIN(NSTROUT,NPROC)
        IF( NSTROUT.EQ.0 )THEN
          NSTROUT = NPROC
        ENDIF
      ELSE
        CALL ABOR1('SUPP: INVALID VALUE OF NOUTTYPE')
      ENDIF

!     INITIALISE MPI-IO INTERFACE IF REQUIRED

      IF( NOUTTYPE.NE.1 .AND. NOUTTYPE.NE.2 )THEN
        IOP=NOUTTYPE-2
        CALL MPE_IOINIT(IOP,NSTROUT,IERR)
        IF( IERR.NE.0 )THEN
          WRITE(NULOUT,'("SUPP: PROBLEM WITH MPE_IOINIT, IERR=",I6)')
     &      IERR
          CALL ABOR1('SUPP: PROBLEM WITH MPE_IOINIT')
        ENDIF
      ENDIF
      ENDIF

!mf   LLFIRST=.FALSE.

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUPP
