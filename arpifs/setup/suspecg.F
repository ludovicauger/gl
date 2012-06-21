      SUBROUTINE SUSPECG(KFILE,PSPVOR,PSPDIV,PSPT,PSPQ,PSPW,PSPS,
     & PSPSV,PSPSP,PSPOR,PSPSPD,PSPSVD,LDINOR,LDSPOR)


      USE YOMMSC   , ONLY : NINTLEN  ,NREALEN
      USE YOMLUN   , ONLY : NULOUT   ,NINISH   ,NULERR
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NFLEVL   ,NFLEVG   ,NSMAX    ,NSPECG   ,NSPEC2G  ,
     &            NSPEC2   ,NS3D     ,NS2D     ,LGPQ     ,LSPQ     ,
     &            LSPL     ,LSPI     ,LGPQIN
      USE YOMCST   , ONLY : R
      USE YOMCT0   , ONLY : NPROC    ,NPROCA   ,NPROCB   ,NPRINTLEV,
     &            LMESSP   ,LGPOROG
      USE YOMOP    , ONLY : CFNISH   ,CFNPL    ,CFNRF    ,CFNGSH   ,
     &            CFNFGI   ,CFNANI
      USE YOMGRB   , ONLY : NGRBZ    ,NGRBT    ,NGRBQ    ,NGRBVO   ,
     &            NGRBLNSP ,NGRBD
      USE YOMTAG   , ONLY : MTAGDISTSP
      USE YOMMPI   , ONLY : MINTET   ,MREALT
      USE YOMMP    , ONLY : NPRCIDS  ,LSPLITIN ,MYPROC   ,MYSETB   ,
     &            NSTRIN   ,NFLDIN   ,NPROCM   ,NPTRLL   ,NBSETLEV ,
     &            NBSETSP  ,NCOMBFLEN
      USE YOMMPG   , ONLY : NPOSSP   ,NDIM0G

#ifdef DOC

!**** *SUSPECG*  - Initialize the spectral fields from GRIB.

!     Purpose.
!     --------
!           Initialize the spectral fields of the model from GRIB file(s)

!**   Interface.
!     ----------
!        *CALL* *SUSPECG(.....)*

!        Explicit arguments :
!        --------------------
!        KFILE : an indicator for which spectral file is to be read
!               KFILE = 0 the CFNISH file is read
!               KFILE = 1 the CFNGSH file is read
!               KFILE = 2 the CFNRF file is read
!               KFILE = 5 the CFNPL file is read
!               KFILE = 6 the CFNFGI file is read
!               KFILE = 7 the CFNANI file is read
!               PSPVOR etc. - spectral fields
!               LDINOR - switch for initializing the orography
!               LDSPOR - switch indicating whether spectral orography
!                        field has been read

!        Implicit arguments :
!        --------------------
!        The spectral fields of the model.
!        The boundary condition fields of the model.

!     Method.
!     -------
!        See documentation

!     Externals.  GRIBEX - GRIB decoding routine
!     ----------  

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS


!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-05-15 (From SUSPEC and CPREP1)
!        R. El Khatib : 95-01-31 new option KFILE=5
!        Modified : 95-01-25 M.Hamrud (use PBGRIB instead of BUFFER IN)
!        Modified : 95-06-06 L.Isaksen (Reordering of spectral arrays)
!        Modified 95-10-01 by M.Hamrud (F90 style passing of args.)
!        Modified : 95-12-22 M.Hamrud    Change of ZREEL layout
!        J.N Thepaut : 96-01-31 new option KFILE=6,7
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

      REAL PSPVOR(:,:),PSPDIV(:,:)
      REAL PSPT  (:,:),PSPQ  (:,:)
      REAL PSPW  (:,:),PSPS  (:,:)
      REAL PSPSPD(:,:),PSPSVD(:,:)
      REAL PSPSV (:,:,:)
      REAL PSPSP (:),PSPOR(:)
! === END OF INTERFACE BLOCK ===


      REAL ZFLD(NSPEC2G)

      INTEGER IGRIB(NSPEC2G+500),IGRIG(NDLON*NDGL)
      INTEGER ISEC0(2),ISEC1(55),ISEC2(22+(NDGEN-NDGSA+1)),
     &        ISEC3(2),ISEC4(42)

      REAL ZFPDAT(4*NSPECG)
      REAL ZSEC2(10+2*(NFLEVG+1)),ZSEC3(2)
      CHARACTER*16 CLFN
      CHARACTER*80 CLFNAME
      CHARACTER*80 CLFNDIR
      CHARACTER*1 CLMODE
      CHARACTER*1 CLDMODE
      INTEGER IGRIBIO(6,(NS3D+1)*NFLEVG+NS2D)

      INTERFACE
      END INTERFACE
!      -----------------------------------------------------------

!*       1.    INITIALIZE SPECTRAL FIELDS FROM GRIB FILE.
!              ------------------------------------------


      I=0

! Initialise igribio data structure
!   1 - grib code
!   2 - level (used in file name)
!   3 - bset to receive this field
!   4 - local level for receiving bset
!   5 - processor directed to perform grib input
!   6 - indicator to show field has been read

!   2d variables

!     orography

      LDSPOR=.FALSE.
      IF( LDINOR .AND. .NOT.LGPOROG )THEN
        LDSPOR=.TRUE.
        I=I+1
        IGRIBIO(1,I)=NGRBZ
        IGRIBIO(2,I)=1
        IGRIBIO(3,I)=NBSETSP
        IGRIBIO(4,I)=1
      ENDIF

!     surface pressure

      I=I+1
      IGRIBIO(1,I)=NGRBLNSP
      IGRIBIO(2,I)=1
      IGRIBIO(3,I)=NBSETSP
      IGRIBIO(4,I)=1

!   3d variables

      DO JLEV=1,NFLEVG

!     temperature

        I=I+1
        IGRIBIO(1,I)=NGRBT
        IGRIBIO(2,I)=JLEV
        IGRIBIO(3,I)=NBSETLEV(JLEV)
        IGRIBIO(4,I)=JLEV-NPTRLL(NBSETLEV(JLEV))+1

!     specific humidity
!     spectral humidity is required if grid-point fields do not exist

        IF( LSPQ .OR. (LGPQ.AND..NOT.LGPQIN) )THEN
          I=I+1
          IGRIBIO(1,I)=NGRBQ
          IGRIBIO(2,I)=JLEV
          IGRIBIO(3,I)=NBSETLEV(JLEV)
          IGRIBIO(4,I)=JLEV-NPTRLL(NBSETLEV(JLEV))+1
        ENDIF

!     vorticity

        I=I+1
        IGRIBIO(1,I)=NGRBVO
        IGRIBIO(2,I)=JLEV
        IGRIBIO(3,I)=NBSETLEV(JLEV)
        IGRIBIO(4,I)=JLEV-NPTRLL(NBSETLEV(JLEV))+1

!     divergence

        I=I+1
        IGRIBIO(1,I)=NGRBD
        IGRIBIO(2,I)=JLEV
        IGRIBIO(3,I)=NBSETLEV(JLEV)
        IGRIBIO(4,I)=JLEV-NPTRLL(NBSETLEV(JLEV))+1
      ENDDO
      ISHMAX=I

      IF( LSPLITIN )THEN
        ISTRIN=NSTRIN
        ISTRIN=MIN(NSTRIN,NPROC)
        IF( ISTRIN.EQ.0 )THEN
          ISTRIN=NPROC
        ENDIF
        IF( NFLDIN.EQ.0 )THEN
          IFLDIN=ISHMAX
        ELSE
          IFLDIN=MIN(NFLDIN,ISHMAX)
        ENDIF
        IFLDIN=MAX(1,MIN(IFLDIN,(NCOMBFLEN*NPROC)/NSPEC2G))
        IF( NPROC.EQ.1.OR..NOT.LMESSP )THEN
          ISTRIN=1
          IFLDIN=1
        ENDIF
      ELSE
        ISTRIN=1
        IFLDIN=1
      ENDIF


! Now determine which nodes will be responsible for performing data
! input using a simple modulo function

      DO J=1,ISHMAX
        IGRIBIO(5,J)=MOD(J-1,ISTRIN)+1
        IGRIBIO(6,J)=0
      ENDDO
      
      IUNITSH=NINISH

      WRITE(UNIT=NULOUT,FMT='(A)') ' READ SPECTRAL DATA FROM GRIB '
      IF (KFILE.EQ.0) THEN
        CLFN=CFNISH
        WRITE(UNIT=NULOUT,FMT='(A,A)')
     &    ' INITIAL DATA TO BE READ FROM FILE ',CLFN
      ELSEIF (KFILE.EQ.1) THEN
        CLFN=CFNGSH
        WRITE(UNIT=NULOUT,FMT='(A,A)')
     &    ' STARTING POINT FOR MINIMIZATION TO BE READ FROM FILE ',CLFN
      ELSEIF (KFILE.EQ.2) THEN
        CLFN=CFNRF
        WRITE(UNIT=NULOUT,FMT='(A,A)')
     &    ' REFERENCE DATA TO BE READ FROM FILE ',CLFN
      ELSEIF (KFILE.EQ.5) THEN
        CLFN=CFNPL
        WRITE(UNIT=NULOUT,FMT='(A,A)')
     &    ' PRE-PROCESSED SPECTRAL DATA TO BE READ FROM FILE ',CLFN
      ELSEIF (KFILE.EQ.6) THEN
        CLFN=CFNFGI
        WRITE(UNIT=NULOUT,FMT='(A,A)')
     &    ' LOW RESOLUTION FG TO BE READ FROM FILE ',CLFN
      ELSEIF (KFILE.EQ.7) THEN
        CLFN=CFNANI
        WRITE(UNIT=NULOUT,FMT='(A,A)')
     &    ' LOW RESOLUTION AN TO BE READ FROM FILE ',CLFN
      ELSE
        WRITE(NULERR,
     &   '('' INVALID ARGUMENT TO SUSPECG, KFILE='',I3)')KFILE
        CALL ABOR1(' INVALID ARGUMENT TO SUSPECG ')
      ENDIF

      IF( LSPLITIN )THEN
        CLFNDIR='d_'//CLFN
        ILENDIR=INDEX(CLFNDIR,' ')-1
      ELSE
        IF( MYPROC.EQ.1 .AND. ISHMAX.GT.0 )THEN
          CALL PBOPEN(IUNITSH,CLFN,'r',IRET)
          IF(IRET.NE.0) THEN
            WRITE(NULERR,'("SUSPECG: PROBLEM IN PBOPEN, IRET=",I3,
     &        " FILE=",A)')IRET,CLFN
            CALL ABOR1('SUSPECG: PROBLEM IN PBOPEN')
          ENDIF
        ENDIF
      ENDIF

      I1SPEC=4*NSPECG*NINTLEN
      I2SPEC=NSPEC2G
      IBLEN= NSPEC2G*NREALEN

      LLFCALL=.TRUE.

      DO JFLOOP=1,ISHMAX,IFLDIN

        DO JFLD=JFLOOP,MIN(ISHMAX,JFLOOP+IFLDIN-1)

  990     CONTINUE

          IF( LSPLITIN )THEN
            LLREAD=IGRIBIO(5,JFLD).EQ.MYPROC
          ELSE
            LLREAD=MYPROC.EQ.1
          ENDIF

          IF( LLREAD )THEN

            IF( LSPLITIN )THEN
              WRITE(CLFNAME,'(A,A,I3.3,A,I2.2)')
     &          CLFNDIR(1:ILENDIR),'/',
     &          IGRIBIO(1,JFLD),'.',IGRIBIO(2,JFLD)
              CLMODE='R'
              CALL PBOPEN(IUNITSH,CLFNAME,CLMODE,IRET)
              IF( IRET.NE.0 )THEN
                WRITE(NULERR,'(" SUSPECG: RETURN CODE FROM PBOPEN =",
     &            I6,1X,A)')IRET,CLFNAME
                CALL ABOR1 (' SUSPECG : ERROR ON PBOPEN')
              ENDIF
            ENDIF

            CALL PBGRIB(IUNITSH,IGRIB,I1SPEC,ILONS,IRET)

            IF( LSPLITIN )THEN
              IF( IRET .NE. 0) THEN
                WRITE(NULERR,'(" SUSPECG : RETURN CODE FROM PBGRIB = ",
     &            I6,1X,A)') IRET,CLFNAME
                CALL ABOR1(' SUSPECG : ERROR ON PBGRIB')
              ENDIF
            ELSE
              IF( IRET.EQ.-1 )THEN
                GOTO 152
              ENDIF
            ENDIF


            IGRIBLEN=(ILONS+(NINTLEN-1))/NINTLEN
            CLDMODE='D'
            CALL GRIBEX(ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,
     &                  ZFPDAT,I2SPEC,IGRIB,IGRIBLEN,IWORD,CLDMODE,IERR)

            IF( IERR.NE.0 )THEN
              IF( LSPLITIN )THEN
                WRITE(NULERR,'(" SUSPECG : RETURN CODE FROM GRIBEX = ",
     &            I6,1X,A)') IERR,CLFNAME
              ELSE
                WRITE(NULERR,'(" SUSPECG : RETURN CODE FROM GRIBEX = ",
     &            I6)')IERR
              ENDIF
              CALL ABOR1(' SUSPECG : ERROR ON GRIBEX')
            ENDIF

            IF( LSPLITIN )THEN
              CALL  PBCLOSE(IUNITSH,IRET)
              IF( IRET.NE.0 )THEN
                WRITE(NULERR,'(" SUSPECG : RETURN CODE FROM PBCLOSE = ",
     &            I6,1X,A)') IRET,CLFNAME
                CALL ABOR1(' SUSPECG : ERROR ON PBCLOSE')
              ENDIF
            ENDIF

            IPARAM=ISEC1(6)
            ILEVEL=ISEC1(8)
            IF( IPARAM.EQ.NGRBZ )THEN
              ILEVEL=1
            ENDIF
            IF (NPRINTLEV.GE.1) THEN
              WRITE(NULOUT,'(" GRIB CODE ",I3," LEVEL ",I2,
     &         " READ FROM SPECTRAL DATA FILE")') IPARAM,ILEVEL
            ENDIF

!      check some parameters

            IF( ISEC2(2).NE.NSMAX )THEN
              WRITE(NULERR,*) ' RESOLUTION OF MODEL ',NSMAX
     &                       ,' ,OF INITIAL DATA ',ISEC2(2)
              CALL ABOR1(' SUSPECG: DATA HAS INCORRECT RESOLUTION')
            ENDIF
            IF( ILEVEL.GT.NFLEVG )THEN
              WRITE(NULERR,*) ' NFLEVG=',NFLEVG
     &                       ,' INITIAL DATA LEVEL=',ILEVEL
              CALL ABOR1(' SUSPECG: DATA HAS INVALID LEVEL')
            ENDIF
            IF( LSPLITIN )THEN
              IF( IPARAM.NE.IGRIBIO(1,JFLD) )THEN
                WRITE(NULERR,*) ' IPARAM=',IPARAM
     &                         ,' EXPECTED=',IGRIBIO(1,JFLD)
                CALL ABOR1(' SUSPECG: UNEXPECTED IPARAM IN GRIB FILE')
              ENDIF
              IF( ILEVEL.NE.IGRIBIO(2,JFLD) )THEN
                WRITE(NULERR,*) ' ILEVEL=',ILEVEL
     &                         ,' EXPECTED=',IGRIBIO(2,JFLD)
                CALL ABOR1(' SUSPECG: UNEXPECTED ILEVEL IN GRIB FILE')
              ENDIF
            ENDIF

!      record/communicate field index

            IF( LSPLITIN )THEN
              IGRIBIO(6,JFLD)=1
              IFLD=JFLD
            ELSE
              LLFOUND=.FALSE.
              DO J=1,ISHMAX
                IF( IGRIBIO(1,J).EQ.IPARAM .AND.
     &              IGRIBIO(2,J).EQ.ILEVEL )THEN
                  IFLD=J
                  IGRIBIO(6,IFLD)=1
                  LLFOUND=.TRUE.
                ENDIF
              ENDDO
              IF( .NOT.LLFOUND )THEN
                WRITE(NULOUT,'("SUSPECG: SKIPPING OVER FIELD,",
     &            "GRIB CODE=",I3," LEVEL=",I3)') IPARAM,ILEVEL
                GOTO 990
              ENDIF
              IF( LMESSP )THEN
                DO JB=1,NPROCB
                  DO JA=1,NPROCA
                    ISND =(JB-1)*NPROCA + JA
                    ITAG=MTAGDISTSP+JFLD
                    IF( NPROC.GT.1 )THEN
                      CALL MPE_SEND(IFLD,1,MINTET,NPRCIDS(ISND),
     &                        ITAG,0,0,0,IERR)
                      IF( IERR.LT.0 )THEN
                        CALL ABOR1(' SUSPECG: ERROR IN MPE_SEND (IFLD)')
                      ENDIF
                    ENDIF
                  ENDDO
                ENDDO
              ENDIF
            ENDIF

!     copy field (and reorder)

            II=0
            DO JM=0,NSMAX
              IPROCA = NPROCM(JM)
              DO JN=JM,NSMAX
                IDIST=NDIM0G(JM)+(JN-JM)*2
                II=II+1
                ZFLD(IDIST)=ZFPDAT(II)
                IDIST=IDIST+1
                II=II+1
                IF(JM.NE.0) THEN
                  ZFLD(IDIST)=ZFPDAT(II)
                ELSE
                  ZFLD(IDIST)=0.0
                ENDIF
              ENDDO
            ENDDO

!     send spectral fields to processors

            IBSET=IGRIBIO(3,IFLD)
            DO JA=1,NPROCA
              ILEN = NPOSSP(JA+1)-NPOSSP(JA)
              IF( ILEN.GT.0 )THEN
                ISND = (IBSET-1) * NPROCA + JA
                ITAG=MTAGDISTSP+(IPARAM*NFLEVG+ILEVEL)*NPROC+ISND
                IF( NPROC.GT.1 )THEN
                  CALL MPE_SEND(ZFLD(NPOSSP(JA)),ILEN,MREALT,
     &                          NPRCIDS(ISND),ITAG,0,0,0,IERR)
                  IF( IERR.LT.0 )THEN
                    CALL ABOR1(' SUSPECG : ERROR IN MPE_SEND (ZFLD)')
                  ENDIF
                ENDIF
              ENDIF 
            ENDDO

          ENDIF

        ENDDO

        DO JFLD=JFLOOP,MIN(ISHMAX,JFLOOP+IFLDIN-1)

          IF( LSPLITIN )THEN
            IFLD=JFLD
          ELSE
            IF( LMESSP )THEN
              IF( NPROC.GT.1 )THEN
                ILEN=1
                IRCV=1
                ITAG=MTAGDISTSP+JFLD
                CALL MPE_RECV(IFLD,ILEN,MINTET,NPRCIDS(IRCV),
     &                        ITAG,0,0,0,ILRECV,IRCVID,IRCVTG,IERR)
                IF (IERR.LT.0 .OR. ILRECV.NE.ILEN ) THEN
                  CALL ABOR1(' SUSPECG:ERROR IN MPE_RECV (IFLD)')
                ENDIF
              ENDIF
            ENDIF
          ENDIF
          IPARAM=IGRIBIO(1,IFLD)
          ILEVEL=IGRIBIO(2,IFLD)
          IBSET =IGRIBIO(3,IFLD)
          ILOCLV=IGRIBIO(4,IFLD)
          
          IF( IBSET.EQ.MYSETB )THEN

            IF( NSPEC2.GT.0 )THEN
              IRCV=IGRIBIO(5,IFLD)
              ITAG=MTAGDISTSP+(IPARAM*NFLEVG+ILEVEL)*NPROC+MYPROC
              IF( NPROC.GT.1 )THEN
                CALL MPE_RECV(ZFLD,NSPEC2,MREALT,NPRCIDS(IRCV),ITAG,0,
     &                      0,0,ILEN,ISENDER,ITAGR,IERR)
                IF( IERR.LT.0 )THEN
                  CALL ABOR1(' SUSPECG : ERROR IN MPE_RECV (ZFLD)')
                ENDIF
                IF( ILEN.NE.NSPEC2 )THEN
                  CALL ABOR1(' SUSPECG: INVALID RECEIVE MESSAGE LENGTH')
                ENDIF
              ENDIF
            ENDIF

            IF    ( IPARAM.EQ.NGRBZ )THEN
              DO J=1,NSPEC2
                PSPOR(J)=ZFLD(J)
              ENDDO
            ELSEIF( IPARAM.EQ.NGRBT )THEN
              DO J=1,NSPEC2
                PSPT(ILOCLV,J)=ZFLD(J)
              ENDDO
            ELSEIF( IPARAM.EQ.NGRBQ.AND..NOT.LGPQ) THEN
              DO J=1,NSPEC2
                PSPQ(ILOCLV,J)=ZFLD(J)
              ENDDO
            ELSEIF( IPARAM.EQ.NGRBQ.AND.LGPQ.AND..NOT.LGPQIN)THEN
              CONTINUE
            ELSEIF( IPARAM.EQ.NGRBVO )THEN
              DO J=1,NSPEC2
                PSPVOR(ILOCLV,J)=ZFLD(J)
              ENDDO
            ELSEIF( IPARAM.EQ.NGRBLNSP )THEN
              DO J=1,NSPEC2
                PSPSP(J)=ZFLD(J)
              ENDDO
            ELSEIF( IPARAM.EQ.NGRBD )THEN
              DO J=1,NSPEC2
                PSPDIV(ILOCLV,J)=ZFLD(J)
              ENDDO
            ELSE
              CALL ABOR1(' SUSPECG: INVALID IPARAM RECEIVED')
            ENDIF

          ENDIF

!      1.5  INITIALIZE GRID-POINT FIELD FROM SPECTRAL
          IF( IPARAM.EQ.NGRBQ.AND.LGPQ.AND..NOT.LGPQIN)THEN
            CALL SUSPGPG(ZFLD,IPARAM,ILEVEL,LLFCALL)
            LLFCALL=.FALSE.
          ENDIF

        ENDDO


! Before going around again and sending more fields lets wait till
! all the processor are ready, in particular those that had to do
! output

        IF( LMESSP )THEN
          IF( NPROC.GT.1 )THEN
            CALL MPE_BARRIER(IERR)
            IF( IERR.NE.0 )THEN
              CALL ABOR1(' SUSPECG: ERROR IN MPE_BARRIER')
            ENDIF
          ENDIF
        ENDIF

      ENDDO

152   CONTINUE
      IF( .NOT.LSPLITIN .AND. MYPROC.EQ.1 .AND. ISHMAX.GT.0 )THEN
        CALL PBCLOSE(IUNITSH,IRET)
        IF(IRET.NE.0) THEN
          WRITE(NULERR,'(A,I2)')
     &      'SUSPECG: PROBLEM IN PBCLOSE, IRET=',IRET
          CALL ABOR1('SUSPECG: PROBLEM IN PBCLOSE')
        ENDIF
        LLALLREAD=.TRUE.
        DO J=1,ISHMAX
          IF( IGRIBIO(5,J).EQ.MYPROC )THEN
            IF( IGRIBIO(6,J).NE.1 )THEN
              WRITE(NULERR,'("SUSPECG: MISSING FIELD, GRIB CODE=",
     &          I3)') IGRIBIO(1,J)
              LLALLREAD=.FALSE.
            ENDIF
          ENDIF
        ENDDO
        IF( .NOT.LLALLREAD )THEN
          CALL ABOR1('SUSPECG: MISSING FIELDS')
        ENDIF
      ENDIF


!*       1.6   LIQUID WATER
      IF (LSPL) THEN
        DO JLEV=1,NFLEVL
          DO JNM=1,NSPEC2
            PSPW(JLEV,JNM)=0.0
          ENDDO
        ENDDO
      ENDIF

!*       1.7   ICE
      IF (LSPI) THEN
        DO JLEV=1,NFLEVL
          DO JNM=1,NSPEC2
            PSPS(JLEV,JNM)=0.0
          ENDDO
        ENDDO
      ENDIF


!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUSPECG
