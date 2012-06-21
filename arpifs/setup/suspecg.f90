      SUBROUTINE SUSPECG(KFILE,PSPVOR,PSPDIV,PSPT,PSPQ,PSPO3,PSPW,
     &     PSPS,PSPSPD,PSPSVD,PSPSV,PSPSP,PSPOR,LDINOR,LDSPOR)


      USE YOMMSC   , ONLY : NINTLEN  ,NREALEN
      USE YOMLUN   , ONLY : NULOUT   ,NINISH   ,NULERR
      USE YOMDIM   , ONLY : NDGSA    ,NDGEN    ,NFLEVL   ,NFLEVG   ,
     &            NSMAX    ,NSPECG   ,NSPEC2G  ,NSPEC2   ,NS3D     ,
     &            NS2D     ,LGPQ     ,LSPQ     ,LSPO3    ,LSPL     ,
     &            LSPI     ,LGPQIN   ,NFPASS
      USE YOMCT0   , ONLY : NPROC    ,NPRINTLEV,NPRTRW   ,
     &            LMESSP   ,LGPOROG
      USE YOMOP    , ONLY : CFNISH   ,CFNPL    ,CFNRF    ,CFNGSH   ,
     &            CFNFGI   ,CFNANI
      USE YOMGRB   , ONLY : NGRBZ    ,NGRBT    ,NGRBQ    ,NGRBVO   ,
     &            NGRBLNSP ,NGRBD    ,NGRBO3
      USE YOMTAG   , ONLY : MTAGDISTSP
      USE YOMMPI   , ONLY : MINTET   ,MREALT
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSETV   ,NSTRIN   ,
     &            NFLDIN   ,NINTYPE  ,NPROCM   ,NPTRLL   ,NBSETLEV ,
     &            NBSETSP  ,NCOMBFLEN
      USE YOMMPG   , ONLY : NPOSSP   ,NDIM0G
      USE YOMVFP   , ONLY : LSPINT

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
!        M. Fisher : 97-05-01 Set PSPSV to zero
!        Modified 97-11-28 by E.Holm (Ozone included)
!        M. Hamrud : 98-05-20 Distribute GRIB decoding
!        M.Hamrud  : 98-08-10 Internal int. from low to high resolution
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

      REAL PSPVOR(:,:),PSPDIV(:,:)
      REAL PSPT  (:,:),PSPQ  (:,:)
      REAL PSPO3 (:,:),PSPW  (:,:)
      REAL PSPS  (:,:),PSPSPD(:,:)
      REAL PSPSVD(:,:)
      REAL PSPSV (:,:,:)
      REAL PSPSP (:),PSPOR(:)
! === END OF INTERFACE BLOCK ===


      REAL ZFLD(NSPEC2G)

      INTEGER IGRIB(NSPEC2G+500),IGRIBS(NSPEC2G+500)
      INTEGER ISEC0(2),ISEC1(55),ISEC2(22+(NDGEN-NDGSA+1)),
     &        ISEC3(2),ISEC4(42)

      REAL ZFPDAT(4*NSPECG)
      REAL ZSEC2(10+2*(NFLEVG+1)),ZSEC3(2)
      CHARACTER*16 CLFN
      CHARACTER*1 CLDMODE
      INTEGER IGRIBIO(6,(NS3D+1)*NFLEVG+NS2D)
      INTEGER IDIST(NSPEC2G)
      LOGICAL LLEOFP(NPROC)

!      -----------------------------------------------------------


!*       1.    INITIALIZE SPECTRAL FIELDS FROM GRIB FILE.
!              ------------------------------------------


      LLSPINT=LSPINT.AND.(KFILE.EQ.6.OR.KFILE.EQ.7)

      II=0
      DO JM=0,NSMAX
        DO JN=JM,NSMAX
          IDIST(II+1)=NDIM0G(JM)+(JN-JM)*2
          IDIST(II+2)=NDIM0G(JM)+(JN-JM)*2+1
          II=II+2
        ENDDO
      ENDDO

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
      I=0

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

        IF(LSPQ.OR.(LGPQ.AND..NOT.LGPQIN).OR.(LGPQ.AND.LLSPINT))THEN
          I=I+1
          IGRIBIO(1,I)=NGRBQ
          IGRIBIO(2,I)=JLEV
          IF(LSPQ) THEN
            IGRIBIO(3,I)=NBSETLEV(JLEV)
          ELSE
            IGRIBIO(3,I)=NBSETSP
          ENDIF
          IGRIBIO(4,I)=JLEV-NPTRLL(NBSETLEV(JLEV))+1
        ENDIF

!     ozone
!     spectral ozone is needed in data assimilation

        IF( LSPO3 )THEN
          I=I+1
          IGRIBIO(1,I)=NGRBO3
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
      IGRIBIO(6,1:ISHMAX)=0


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
      IFLDIN=MIN(IFLDIN,NPROC)
      IF( NPROC.EQ.1.OR..NOT.LMESSP )THEN
        ISTRIN=1
        IFLDIN=1
      ENDIF


      
      IUNITSH=NINISH

      WRITE(UNIT=NULOUT,FMT='(A)') ' READ SPECTRAL DATA FROM GRIB '
      IF(LLSPINT) WRITE(NULOUT,'(A)')
     & ' INPUT DATA AT DIFFERENT RESOLUTION'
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

      IF( MYPROC.EQ.1 .AND. ISHMAX.GT.0 )THEN
        CALL PBOPEN(IUNITSH,CLFN,'r',IRET)
        IF(IRET.NE.0) THEN
          WRITE(NULERR,'("SUSPECG: PROBLEM IN PBOPEN, IRET=",I3,
     &      " FILE=",A)')IRET,CLFN
          CALL ABOR1('SUSPECG: PROBLEM IN PBOPEN')
        ENDIF
      ENDIF

      I1SPEC=4*NSPECG*NINTLEN
      I2SPEC=NSPEC2G

      IF (LLSPINT) THEN
        LLFCALL=.FALSE.
      ELSE
        LLFCALL=.TRUE.
      ENDIF
      LLEOF=.FALSE.
      ILAST=NPROC
      LLEOFP(:)=.FALSE.
      DO 
        IF(ILAST.EQ.0) EXIT
        IF(LLEOF) THEN
          ILAST=0
          IGRIBLENS=1
          IGRIBS(1)=ILAST
        ENDIF
        IF( MYPROC.EQ.1 .AND. ISHMAX.GT.0 )THEN
          DO JROC=1,NPROC
            ITAG=MTAGDISTSP+JROC
            IF(.NOT.LLEOF) THEN
              CALL PBGRIB(IUNITSH,IGRIBS,I1SPEC,ILONS,IRET)
              IF(IRET.EQ.-1) THEN
                LLEOF=.TRUE.
                IGRIBLENS=1
                ILAST=JROC-1
                IGRIBS(1)=ILAST
              ELSEIF(IRET.LT.0) THEN
                WRITE(NULERR,'("SUSPECG: PROBLEM IN PBGRIB, IRET=",I3,
     &           " FILE=",A)')IRET,CLFN
                CALL ABOR1('SUSPECG: PROBLEM IN PBGRIB')
              ELSE
                IGRIBLENS=(ILONS+(NINTLEN-1))/NINTLEN
              ENDIF
            ENDIF
            ISND=JROC
            IF(ISND.NE.MYPROC.AND..NOT.LLEOFP(JROC)) THEN
              CALL MPE_SEND(IGRIBS,IGRIBLENS,MINTET,NPRCIDS(ISND),
     &         ITAG,0,0,0,IERR)
              IF( IERR.LT.0 )THEN
                CALL ABOR1(' SUSPECG: ERROR IN MPE_SEND (IFLD)')
              ENDIF
              IF(IGRIBLENS.EQ.1) LLEOFP(JROC)=.TRUE.
            ELSE
              IGRIBLEN=IGRIBLENS
              IGRIB(1:IGRIBLEN)=IGRIBS(1:IGRIBLEN)
            ENDIF
          ENDDO
        ELSEIF (ISHMAX.GT.0.AND..NOT.LLEOF) THEN
          ITAG=MTAGDISTSP+MYPROC
          IRCV=1
          CALL MPE_RECV(IGRIB,I1SPEC,MINTET,NPRCIDS(IRCV),
     &     ITAG,0,0,0,ILRECV,IRCVID,IRCVTG,IERR)
          IGRIBLEN=ILRECV
          IF (IERR.LT.0 ) THEN
            CALL ABOR1(' SUSPECG:ERROR IN MPE_RECV (IFLD)')
          ENDIF
          IF(ILRECV.EQ.1) THEN
            LLEOF=.TRUE.
            ILAST=IGRIB(1)
          ENDIF
        ENDIF

        IF( NPROC.GT.1 )THEN
          CALL MPE_BARRIER(IERR)
          IF( IERR.NE.0 )THEN
            CALL ABOR1(' SUSPECG: ERROR IN MPE_BARRIER 1')
          ENDIF
        ENDIF


        LLREAD=MYPROC.LE.ILAST

        IF( LLREAD )THEN
            

          CLDMODE='D'
          CALL GRIBEX(ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,
     &                  ZFPDAT,I2SPEC,IGRIB,IGRIBLEN,IWORD,CLDMODE,IERR)

          IF( IERR.NE.0 )THEN
            WRITE(NULERR,'(" SUSPECG : RETURN CODE FROM GRIBEX = ",
     &       I6)')IERR
            CALL ABOR1(' SUSPECG : ERROR ON GRIBEX')
          ENDIF
          IF (LLSPINT) THEN
            ISMAXI=ISEC2(2)
            CALL SUB_SPINT(ZFPDAT,I2SPEC,ISMAXI,NSMAX)
          ENDIF

          IPARAM=ISEC1(6)
          ILEVEL=ISEC1(8)
          IF( IPARAM.EQ.NGRBZ )THEN
            ILEVEL=1
          ENDIF
          IF (NPRINTLEV.GE.1) THEN
            WRITE(NULOUT,'(" GRIB CODE ",I3," LEVEL ",I2,
     &       " READ FROM SPECTRAL DATA FILE")') IPARAM,ILEVEL
          ENDIF

!      check some parameters

          IF( ISEC2(2).NE.NSMAX .AND. .NOT. LLSPINT )THEN
            WRITE(NULERR,*) ' RESOLUTION OF MODEL ',NSMAX
     &       ,' ,OF INITIAL DATA ',ISEC2(2)
            CALL ABOR1(' SUSPECG: DATA HAS INCORRECT RESOLUTION')
          ENDIF
          IF( ILEVEL.GT.NFLEVG )THEN
            WRITE(NULERR,*) ' NFLEVG=',NFLEVG
     &       ,' INITIAL DATA LEVEL=',ILEVEL
            CALL ABOR1(' SUSPECG: DATA HAS INVALID LEVEL')
          ENDIF

!      record/communicate field index

          LLFOUND=.FALSE.
          IFLD=0
          DO J=1,ISHMAX
            IF( IGRIBIO(1,J).EQ.IPARAM .AND.
     &       IGRIBIO(2,J).EQ.ILEVEL )THEN
              IFLD=J
              LLFOUND=.TRUE.
            ENDIF
          ENDDO
          IF( .NOT.LLFOUND )THEN
            WRITE(NULOUT,'("SUSPECG: SKIPPING OVER FIELD,",
     &       "GRIB CODE=",I3," LEVEL=",I3)') IPARAM,ILEVEL
          ENDIF
        ELSE
          IFLD=0
        ENDIF
        
        IF( NPROC.GT.1 )THEN
          DO JROC=1,NPROC
            ISND =JROC
            ITAG=MTAGDISTSP
            CALL MPE_SEND(IFLD,1,MINTET,NPRCIDS(ISND),
     &       ITAG,0,0,0,IERR)
            IF( IERR.LT.0 )THEN
              CALL ABOR1(' SUSPECG: ERROR IN MPE_SEND (IFLD)')
            ENDIF
          ENDDO
        ENDIF

!     copy field (and reorder)
        IF(IFLD.NE.0) THEN
          II=0
          DO JN=0,NSMAX
            ZFPDAT(II+2)=0.0
            II=II+2
          ENDDO
          DO JNM=1,NSPEC2G
            ZFLD(IDIST(JNM))=ZFPDAT(JNM)
          ENDDO

!     send spectral fields to processors

          IBSET=IGRIBIO(3,IFLD)
          DO JA=1,NPRTRW
            ILEN = NPOSSP(JA+1)-NPOSSP(JA)
            IF( ILEN.GT.0 )THEN
              CALL SET2PE(ISND,0,0,JA,IBSET)
              ITAG=MTAGDISTSP+(IPARAM*NFLEVG+ILEVEL)*NPROC+ISND
              IF( NPROC.GT.1 )THEN
                CALL MPE_SEND(ZFLD(NPOSSP(JA)),ILEN,MREALT,
     &           NPRCIDS(ISND),ITAG,0,0,0,IERR)
                IF( IERR.LT.0 )THEN
                  CALL ABOR1(' SUSPECG : ERROR IN MPE_SEND (ZFLD)')
                ENDIF
              ENDIF
            ENDIF 
          ENDDO

        ENDIF


        DO JFLD=1,NPROC

          IF( NPROC.GT.1 )THEN
            ILEN=1
            IRCV=JFLD
            ITAG=MTAGDISTSP
            CALL MPE_RECV(IFLD,ILEN,MINTET,NPRCIDS(IRCV),
     &       ITAG,0,0,0,ILRECV,IRCVID,IRCVTG,IERR)
            IF (IERR.LT.0 .OR. ILRECV.NE.ILEN ) THEN
              CALL ABOR1(' SUSPECG:ERROR IN MPE_RECV (IFLD)')
            ENDIF
          ENDIF

          IF(IFLD.NE.0) THEN
            IGRIBIO(6,IFLD)=1
            IPARAM=IGRIBIO(1,IFLD)
            ILEVEL=IGRIBIO(2,IFLD)
            IBSET =IGRIBIO(3,IFLD)
            ILOCLV=IGRIBIO(4,IFLD)
          
            IF( IBSET.EQ.MYSETV )THEN

              IF( NSPEC2.GT.0 )THEN
                IRCV=JFLD
                ITAG=MTAGDISTSP+(IPARAM*NFLEVG+ILEVEL)*NPROC+MYPROC
                IF( NPROC.GT.1 )THEN
                  CALL MPE_RECV(ZFLD,NSPEC2,MREALT,NPRCIDS(IRCV),ITAG,0,
     &             0,0,ILEN,ISENDER,ITAGR,IERR)
                  IF( IERR.LT.0 )THEN
                    CALL ABOR1(' SUSPECG : ERROR IN MPE_RECV (ZFLD)')
                  ENDIF
                  IF( ILEN.NE.NSPEC2 )THEN
                    CALL ABOR1
     &               (' SUSPECG: INVALID RECEIVE MESSAGE LENGTH')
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
              ELSEIF( IPARAM.EQ.NGRBQ.AND.LGPQ.AND.
     &           (.NOT.LGPQIN.OR.LLSPINT))THEN
                CONTINUE
              ELSEIF( IPARAM.EQ.NGRBO3) THEN
                DO J=1,NSPEC2
                  PSPO3(ILOCLV,J)=ZFLD(J)
                ENDDO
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
            IF( IPARAM.EQ.NGRBQ.AND.LGPQ.AND.
     &       (.NOT.LGPQIN.OR.LLSPINT))THEN
              CALL SUSPGPG(ZFLD,IPARAM,ILEVEL,LLFCALL)
              LLFCALL=.FALSE.
            ENDIF
          ENDIF

       ENDDO


! Before going around again and sending more fields lets wait till
! all the processor are ready, in particular those that had to do
! output

       IF( NPROC.GT.1 )THEN
         CALL MPE_BARRIER(IERR)
         IF( IERR.NE.0 )THEN
           CALL ABOR1(' SUSPECG: ERROR IN MPE_BARRIER')
         ENDIF
       ENDIF

      ENDDO

      IF( NPROC.GT.1 )THEN
        CALL MPE_BARRIER(IERR)
        IF( IERR.NE.0 )THEN
          CALL ABOR1(' SUSPECG: ERROR IN MPE_BARRIER')
        ENDIF
      ENDIF

      IF( MYPROC.EQ.1 .AND. ISHMAX.GT.0 )THEN
        CALL PBCLOSE(IUNITSH,IRET)
        IF(IRET.NE.0) THEN
          WRITE(NULERR,'(A,I2)')
     &      'SUSPECG: PROBLEM IN PBCLOSE, IRET=',IRET
          CALL ABOR1('SUSPECG: PROBLEM IN PBCLOSE')
        ENDIF
      ENDIF
      
      IF( ISHMAX.GT.0 )THEN
        LLALLREAD=.TRUE.
        DO J=1,ISHMAX
          IF( IGRIBIO(6,J).NE.1 )THEN
            WRITE(NULERR,'("SUSPECG: MISSING FIELD, GRIB CODE=",
     &       I3)') IGRIBIO(1,J)
            LLALLREAD=.FALSE.
          ENDIF
        ENDDO
        IF( .NOT.LLALLREAD )THEN
          CALL ABOR1('SUSPECG: MISSING FIELDS')
        ENDIF
      ENDIF


!*       1.6   LIQUID WATER
      IF (LSPL) THEN
        PSPW(:,:)=0.0
      ENDIF

!*       1.7   ICE
      IF (LSPI) THEN
        PSPS(:,:)=0.0
      ENDIF

!*       1.8   SCALAR VARIABLES
      IF(NFPASS.NE.0) THEN
        PSPSV (:,:,:) = 0.0
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUSPECG
