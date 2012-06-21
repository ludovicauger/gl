      SUBROUTINE SUSPECB(KFILE,PSPVOR,PSPDIV,PSPSP,PSPOR)


      USE YOMMSC   , ONLY : NINTLEN
      USE YOMLUN   , ONLY : NULOUT   ,NINMSH   ,NINISH   ,NFGISH   ,
     &            NULCONT  ,NULROTC  ,NBIAS
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NFLEVG   ,NFD2D    ,NFLSUR   ,NSMAX    ,NSPECG   ,
     &            NSPEC2G  ,NSPEC2   ,NS3D     ,NCMAX    ,NCPEC2   ,
     &            NTMAX    ,NTPEC2   ,NUMP     ,NUMCP    ,NUMTP
      USE YOMCST   , ONLY : RDAY     ,RG       ,R
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,VALH     ,VBH      ,
     &            NSTTYP   ,NHTYP    ,RMUCEN   ,RLOCEN   ,RSTRET   ,VP00
      USE YOMLAP   , ONLY : NASM0    ,NACM0    ,NATM0    ,NVALUE   ,
     &            NCVALUE  ,MYMS     ,NSPINDX  ,RLAPDI   ,RCAPIN   ,
     &            RTAPDI
      USE YOMCT0   , ONLY : NCONF    ,NQUAD    ,N2DINI   ,NPROC    ,
     &            NPROCA   ,LARPEGEF ,LMESSP
      USE YOMCT3   , ONLY : NSTEP
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMRIP   , ONLY : NINDAT
      USE YOMOP    , ONLY : CFNISH   ,CNMCA    ,CFNRF    ,CFNGSH   ,
     &            CFNBS    ,LINC
      USE YOMGRB   , ONLY : NGRBS3   ,NGRBS2
      USE YOMDYN   , ONLY : TSTEP    ,REFGEO
      USE YOMLFI   , ONLY : LOPDIL   ,LOPROT
      USE YOMTAG   , ONLY : MTAGDISTSP
      USE YOMMPI   , ONLY : MREALT
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSETA   ,NPROCM
      USE YOMMPG   , ONLY : NPOSSP   ,NDIM0G

#ifdef DOC

!**** *SUSPECB*  - Initialize the spectral fields of barotropic model.

!     Purpose.
!     --------
!           Initialize the spectral fields of the model (barotropic).

!**   Interface.
!     ----------
!        *CALL* *SUSPECB(....)*

!        Explicit arguments :
!        --------------------
!        KFILE : an indicator for which spectral file is to be read
!               KFILE = 0 the CFNISH file is read
!               KFILE = 1 the CFNGSH file is read
!               KFILE = 2 the CFNRF file is read
!               KFILE = 3 the CFNBS file is read
!               PSPVOR etc. - spectral fields

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        FAITOU,FADIES,FACILE,FAIRME,LFIMST,LFILAF,GRIBEX,
!        CHIEN,BALADS,TRAGEO

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17


!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-11-14
!        Modified : 92-02-14 by R. El Khatib (check file with namelist)
!        Modified : 93-04-13 by L. Labbe (Reads FA files for S.W. + orography)
!        D. Giard : 93-08-24 new option KFILE=3 if N2DINI=2
!        Modified : 93-12-09 by F. Bouttier (cleanup the logic)
!        Modified : 94-03-08 by K. YESSAD (NTMAX instead of NSMAX in TRAGEO).
!        Modified : 94-03-09 by L. Labbe (read ICMRFxxxx+nnnn files, 821)
!        Modified : 94-07-26 by D. Giard (managing matrix files)
!        Modified : 94-09-06 by F. Bouttier (update interface with BALAD)
!        Modified : 95-01-25 M.Hamrud (use PBGRIB instead of BUFFER IN)
!        Modified : 95-06-06 L.Isaksen (Reordering of spectral arrays)
!        Modified 95-10-01 by M.Hamrud (F90 style passing of args.)
!        Modified : 95-10-12 F.Veerse (add an argument to BALADS interface)
!        Modified : 96-04-04 L.Isaksen (added an argument to BALADS interface,
!                                       and adapted for Message Passing)
!        Modified : 98-01-19 L.Isaksen (bugfix)
!        Modified : 98-01-19 C.Temperton (changed amplitude of R-H wave)
!        98-03-17: R. EL KHATIB : SPREORD
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0.
!          - removal of LRPOLE in 'CALL CHIEN'.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

      REAL PSPVOR(:,:)
      REAL PSPDIV(:,:)
      REAL PSPSP (:)
      REAL PSPOR (:)

! === END OF INTERFACE BLOCK ===



      REAL ZSPVORT(NFLSUR,NTPEC2), ZSPSPT (NTPEC2)
      REAL ZSPVOR(NFLSUR,NCPEC2), ZSPSP (NCPEC2), ZSPEC (NCPEC2)

      REAL ZGEMU(NDGSA:NDGEN)
      INTEGER IDATEF(11)

      CHARACTER CLFNRF*16,CLR1*5,CLR2*4
      CHARACTER*1 CLMODE, CLDMODE

      REAL ZFPDAT(NSPEC2G), ZFLD(NSPEC2G)
      INTEGER IGRIB(NSPEC2G+500)
#include "fcttim.h"
      PARAMETER(JPMAXLEV=101,JPMAXLAT=1000)
! IF the number of level in the archived data or the number of latitudes
! are greater than the parameters above, an overwriting will take place
! in the call to GRIBEX
      INTEGER   ISEC0(2),ISEC1(125),ISEC2(22+JPMAXLAT),
     &          ISEC3(2),ISEC4(42)
      REAL      ZSEC2(10+2*(JPMAXLEV+1)),ZSEC3(2)

!        0.    RESET ARRAYS
!              ------------

      IF (NFLEVG.NE.1) CALL ABOR1('SUSPECB: NFLEVG.NE.1')

!  Define the PE responsible for the reading of GRIB data

      IOMASTER=1
      LLMORE=.TRUE.
      IRCV=IOMASTER
      ITAILTAG=MTAGDISTSP+999

      DO JJ=1,NSPEC2
        PSPVOR(1,JJ)=0.
        PSPDIV(1,JJ)=0.
        PSPSP(JJ)=0.
        PSPOR(JJ)=0.
      ENDDO

!      -----------------------------------------------------------

!*       1.    All 2-D MODELS.
!              ---------------

      IF((NCONF.EQ.201).OR.(NCONF.EQ.121).OR.(NCONF.EQ.321).OR.
     &   (NCONF.EQ.421).OR.(NCONF.EQ.521).OR.(NCONF.EQ.621).OR.
     &   (NCONF.EQ.821).OR.
     &   (NCONF.EQ.202).OR.(NCONF.EQ.122).OR.(NCONF.EQ.322).OR.
     &   (NCONF.EQ.422).OR.(NCONF.EQ.522).OR.(NCONF.EQ.622).OR.
     &   (NCONF.EQ.822)) THEN

!          1.2. INITIALIZE 2-D FIELDS WITH ROSSBY-HAURWITZ WAVE
!               - - - - - - - - - - - - - - - - - - - - - - -

        IF(N2DINI.EQ.1)THEN
          WRITE(NULOUT,*) 'SUSPECB : SHALLOW-WATER FIELDS ARE',
     &        ' INITIALIZED WITH AN ANALYTIC ROSSBY-HAURWITZ WAVE'
          IF(NCMAX.LT.NSMAX*RSTRET) THEN
            WRITE(NULOUT,*) ' NCMAX HAS TO BE GREATER OR EQUAL'
            WRITE(NULOUT,*) ' TO NSMAX*RSTRET                 '
            WRITE(NULOUT,*) ' IF STRETCHING AND/OR ROTAION    '
            WRITE(NULOUT,*) ' 201 HAS TO BE PRECEEDED BY 911 AND 912'
            CALL ABOR1('NCMAX TOO SMALL')
          ENDIF

!            1.2.1 DEFINE (3,4) WAVE (ON REAL SPHERE)

          IN=4
          IM=3
          DO JJ=1,NCPEC2
            ZSPVOR(1,JJ)=0.
            ZSPEC(JJ)=0.
            ZSPSP(JJ)=0.
          ENDDO

          IF (MYSETA.EQ.NPROCM(IM)) THEN
            ZSPVOR(1,NACM0(IM)+(IN-IM)*2)=8.E-6
            ZSPEC(NACM0(IM)+(IN-IM)*2)=8.E-6
          ENDIF

!            1.2.2 SOLVE LINEAR BALANCE EQUATION ON REAL SPHERE.

          CALL BALADS(.FALSE.,1./RG,1,1,NUMCP,
     &                NCMAX,NACM0,NCPEC2,ZSPEC,ZSPSP)
          DO JJ=1,NCPEC2
            ZSPSP(JJ)=ZSPSP(JJ)*RG
          ENDDO
          IF (MYSETA.EQ.NPROCM(0)) THEN
            ZSPSP(NACM0(0))=REFGEO
          ENDIF
          DO JM=0,NCMAX
            INM=NACM0(JM)+(NCMAX-JM)*2
            ZSPSP(INM  )=0.
            ZSPSP(INM+1)=0.
          ENDDO

          IF(NSTTYP.NE.1 .OR. ABS(RSTRET-1.).GE.1.E-14) THEN

!            1.2.3  TRANSFORM TO STRETCHED/ROTATED SPHERE

!           This is done here because 926 does not work for 2D models
            WRITE(NULOUT,*) 'SUSPECB:TRAGEO IS DONE ON SPVOR and SPSP'
            DO JSP=1,NCPEC2
              ZSPVOR(1,JSP)=RCAPIN(NCVALUE(JSP))*ZSPVOR(1,JSP)
            ENDDO
            IDIR=-1
            IFIELD=1
            IF(NSTTYP.EQ.1)THEN
              ISPORTS=0
            ELSE
              ISPORTS=1
            ENDIF
            ITYP=1
            ZRLOREC=0.0
            CALL TRAGEO(NULROTC,LOPROT,NULCONT,LOPDIL,NULOUT,LMESSP,
     &                 IFIELD,NFLSUR,
     &                 NTMAX,NATM0,NTPEC2,NUMTP,NCMAX,NACM0,NCPEC2,
     &                 NUMCP,MYMS,ISPORTS,ITYP,IDIR,RLOCEN,ZRLOREC,
     &                 ZSPSPT,ZSPSP)
            CALL TRAGEO(NULROTC,LOPROT,NULCONT,LOPDIL,NULOUT,LMESSP,
     &                 IFIELD,NFLSUR,
     &                 NTMAX,NATM0,NTPEC2,NUMTP,NCMAX,NACM0,NCPEC2,
     &                 NUMCP,MYMS,ISPORTS,ITYP,IDIR,RLOCEN,ZRLOREC,
     &                 ZSPVORT,ZSPVOR)
            DO JMLOC=1,NUMP
              IM=MYMS(JMLOC)
              DO JIR=0,MIN(1,IM)
                DO JN=IM,NSMAX
                  INM=NASM0(IM)+(JN-IM)*2+JIR
                  ITM=NATM0(IM)+(JN-IM)*2+JIR
                  PSPVOR(1,INM)=RTAPDI(JN)*ZSPVORT(1,ITM)
                  PSPSP (  INM)=ZSPSPT(ITM)
                ENDDO
              ENDDO
            ENDDO

          ELSE

!            1.2.4. DO NOT TRANSFORM THE SPHERE


            DO JSE=1,NSPEC2
              PSPVOR(1,JSE)=ZSPVOR(1,JSE)
              PSPSP(JSE)=ZSPSP(JSE)
            ENDDO

          ENDIF

!          1.3. INITIALIZE 2-D FIELDS WITH ARPEGE FILE
!               - - - - - - - - - - - - - - - - - - -

        ELSEIF(N2DINI.EQ.2)THEN
          WRITE(NULOUT,*) 'SUSPECB: SW FIELDS ARE READ ',
     &           'FROM ARPEGE FILE'
          IF(.NOT.LARPEGEF)THEN
            CALL ABOR1('INCONSISTENCY BETWEEN LARPEGEF AND L2DINI')
          ENDIF

!          1.3.1 OPEN THE FA FILE

          IF (KFILE.EQ.0) THEN
            WRITE(NULOUT,*) 'ARPEGE FILENAME : ',CFNISH
            IUNTIN = NINISH
            INBARI=0
            CALL FAITOU(IREP,IUNTIN,.TRUE.,CFNISH,'OLD',.TRUE.,
     &       .TRUE.,2,1,INBARI,CNMCA)
          ELSEIF (KFILE.EQ.1) THEN
            WRITE(NULOUT,*) 'ARPEGE FILENAME : ',CFNGSH
            IUNTIN = NINMSH
            INBARI=0
            CALL FAITOU(IREP,IUNTIN,.TRUE.,CFNGSH,'OLD',.TRUE.,
     &       .TRUE.,2,1,INBARI,CNMCA)
          ELSEIF (KFILE.EQ.2) THEN
            CLR1 = CFNRF(1:5)
            CLR2 = CFNRF(6:9)
            IF (LINC) THEN
              IINC=NINT(REAL(NSTEP)*TSTEP/3600.)
            ELSE
              IINC=NSTEP
            ENDIF
            WRITE(CLFNRF,'(A5,A4,''+'',I4.4)') CLR1,CLR2,IINC
            WRITE(NULOUT,*) 'ARPEGE FILENAME : ',CLFNRF
            IUNTIN = NFGISH
            INBARI=0
            CALL FAITOU(IREP,IUNTIN,.TRUE.,CLFNRF,'OLD',.TRUE.,
     &       .TRUE.,2,1,INBARI,CNMCA)
          ELSEIF (KFILE.EQ.3) THEN
            WRITE(NULOUT,*) 'ARPEGE FILENAME : ',CFNBS
            IUNTIN = NBIAS
            INBARI=0
            CALL FAITOU(IREP,IUNTIN,.TRUE.,CFNBS,'OLD',.TRUE.,
     &       .TRUE.,2,1,INBARI,CNMCA)
          ELSE
            WRITE(*,'('' INVALID ARGUMENT TO SUSPECB, KFILE='',
     &            I6)') KFILE
            CALL ABOR1('SUSPECB: ABOR1 CALLED')
          ENDIF
          CALL LFIMST(IREP,IUNTIN,.FALSE.)
          IF (LRFILAF) THEN
            CALL LFILAF(IREP,IUNTIN,.FALSE.)
          ENDIF

!           1.3.2  READ AND TEST SOME FIELDS, CHECK DATE

          ZEPS=1.E-10
          CALL CHIEN(CNMCA,NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,
     &      NDGL,NDLON,NLOEN,NMEN,ZGEMU,NHTYP,1,VP00,VALH,VBH,
     &      NQUAD,0,NDGSA,NDGEN,ZEPS,LLFICP,NULOUT)

          ISEFRE=(NSMAX+1)*(NSMAX+1)

          CALL FADIES(IREP,IUNTIN,IDATEF)
          WRITE(NULOUT,*) 'YOU READ FIELDS OF THE : ',IDATEF(3),' ',
     &      IDATEF(2),' ',IDATEF(1)
          INDAT = IDATEF(1) * 10000 + IDATEF(2) * 100 + IDATEF(3)
          WRITE(NULOUT,*) ' DATE OF THE MODEL : ',NINDAT
          WRITE(NULOUT,*) ' DATE OF THE FILE  : ',INDAT
          IF(.NOT.(NCONF.EQ.821.AND.KFILE.NE.0))THEN

!   -> Allows the sue of any file (any date) as reference file (821 job)

            IF (INDAT.NE.NINDAT) CALL ABOR1('DATE INCOHERENCE')
          ENDIF

!           1.3.3  READ FIELDS & CLOSE FILE

          CALL FACILE(IREP,IUNTIN,'SURF',1,'PRESSION',ZSPEC,.TRUE.)
          CALL SPREORD(1,ZSPEC,PSPSP,.TRUE.)
          CALL FACILE(IREP,IUNTIN,'SPECSURF',1,'GEOPOTENTIEL',
     &                ZSPEC,.TRUE.)
          CALL SPREORD(1,ZSPEC,PSPOR,.TRUE.)
          CALL FACILE(IREP,IUNTIN,'S',1,'FONC.COURANT',ZSPEC,.TRUE.)
          CALL SPREORD(1,ZSPEC,PSPVOR,.TRUE.)
          DO JNM=1,NSPEC2
            PSPVOR(1,JNM)=PSPVOR(1,JNM)*RLAPDI(NVALUE(JNM))
          ENDDO
          CALL FACILE(IREP,IUNTIN,'S',1,'POT.VITESSE',ZSPEC,.TRUE.)
          CALL SPREORD(1,ZSPEC,PSPDIV,.TRUE.)
          DO JNM=1,NSPEC2
            PSPDIV(1,NSPINDX(JNM))=ZSPEC(JNM)*RLAPDI(NVALUE(JNM))
          ENDDO
          CALL FAIRME(IREP,IUNTIN,'UNKNOWN')

!          1.4. INITIALIZE SW FIELDS WITH ECMWF MARS ARCHIVE
!               - - - - - - - - - - - - - - - - - - - - - -

        ELSEIF(N2DINI.EQ.3)THEN

          IUNTIN=NINISH
          IFIELD=NS3D+NFD2D
          I2SPEC=2*NSPECG
          ILENBYT=2*NINTLEN*I2SPEC
          ILENV=2*(1+1)

!  Only the IOMASTER PE reads the GRIB data and distribute it

          IF (MYPROC.EQ.IOMASTER) THEN
            CLMODE='R'
            WRITE(NULOUT,*) 'SUSPECB: SW FIELDS ARE READ ',
     &             'FROM ECMWF MARS RETRIEVE'
            IF (KFILE.EQ.0) THEN
              WRITE(UNIT=NULOUT,FMT='(A,A)')
     &         ' INITIAL DATA TO BE READ FROM FILE ',CFNISH
              CALL PBOPEN(IUNITSH,CFNISH,CLMODE,IRET)
            ELSEIF (KFILE.EQ.1) THEN
              WRITE(UNIT=NULOUT,FMT='(A,A)')
     &        ' STARTING POINT FOR MINIMIZATION TO BE READ FROM FILE '
     &        ,CFNGSH
              CALL PBOPEN(IUNITSH,CFNGSH,CLMODE,IRET)
            ELSEIF (KFILE.EQ.2) THEN
              WRITE(UNIT=NULOUT,FMT='(A,A)')
     &         ' REFERENCE DATA TO BE READ FROM FILE '
     &         ,CFNRF
              CALL PBOPEN(IUNITSH,CFNRF,CLMODE,IRET)
            ELSE
              WRITE(*,'('' INVALID ARGUMENT TO SUSPECB, KFILE='',
     &              I6)') KFILE
              CALL ABOR1('SUSPECB: ABOR1 CALLED')
            ENDIF
            IF(IRET.NE.0) THEN
              WRITE(NULOUT,'(A,I2)')
     &         'SUSPECB: PROBLEM IN PBOPEN, IRET=',IRET
              CALL ABOR1('SUSPECB: PROBLEM IN PBOPEN')
            ENDIF
          ENDIF

          DO JFLD=1,IFIELD
            IF (MYPROC.EQ.IOMASTER) THEN
              CALL PBGRIB(IUNITSH,IGRIB,ILENBYT,ILONS,IRET)
              IF(IRET.EQ.0) THEN
                ILONS=(ILONS+(NINTLEN-1))/NINTLEN
              ELSE      
                WRITE(NULOUT,'(A,I2)')
     &           'SUSPECB: PROBLEM IN PBGRIB, IRET=',IRET
                CALL ABOR1('SUSPECB: PROBLEM IN PBGRIB')
              ENDIF   
              CLDMODE='D'
              CALL GRIBEX(ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,
     &                ZFPDAT,I2SPEC,IGRIB,ILONS,IWORD,CLDMODE,IERR)
              IPARAM=ISEC1(6)
              ILEVTY=ISEC1(7)
              ILEVEL=1
              IREPRM=1
              IF(ISEC2(2).NE.NSMAX) THEN
                WRITE(NULOUT,*) ' RESOLUTION OF MODEL ',NSMAX
     &                         ,' ,OF INITIAL DATA ',ISEC2(2)
                CALL ABOR1('SUSPECB: ABOR1 CALLED')
              ENDIF
              IVAR=0
              LL3D=.FALSE.
              LL2D=.FALSE.
              DO JF=1,NS3D
                IF(IPARAM.EQ.NGRBS3(JF)) THEN
                  WRITE(NULOUT,*) ' PARAM ',IPARAM,' LEVEL ',ILEVEL,
     &            ' FOUND '
                  IVAR=JF
                  LL3D=.TRUE.
                ENDIF
              ENDDO
              DO JF=1,NFD2D
                IF(IPARAM.EQ.NGRBS2(JF)) THEN
                  WRITE(NULOUT,*) ' PARAM ',IPARAM,' LEVEL ',0,' FOUND'
                  IVAR=JF
                  LL2D=.TRUE.
                ENDIF
              ENDDO
              IF(LL3D) THEN
                WRITE(NULOUT,*) ' 3-D FIELD PARAM=',IPARAM
     &          ,' LEVEL= ',ILEVEL,' INITIALIZED FROM GRIB'
              ELSEIF(LL2D) THEN
                WRITE(NULOUT,*) ' 2-D FIELD PARAM=',IPARAM,
     &          ' INITIALIZED FROM GRIB'
              ENDIF
              IREPRM=1
              IF(IREPRM.EQ.1) THEN
                IF (LL3D.OR.LL2D) THEN
                  II=0
                  DO JM=0,NSMAX
                    DO JN=JM,NSMAX
                      IDIST=NDIM0G(JM)+(JN-JM)*2
                      II=II+1
                      ZFLD(IDIST)=ZFPDAT(II)
                      IDIST=IDIST+1
                      II=II+1
                      IF(JM.NE.0) THEN
                        ZFLD(IDIST)=ZFPDAT(II)
                      ELSE
                        ZFLD(IDIST)=0.
                      ENDIF
                    ENDDO
                  ENDDO
                ENDIF
              ELSEIF(IREPRM.EQ.2) THEN

! Reorder and make sure that imaginary m=0 values are set to zero.

                IF (LL3D.OR.LL2D) THEN
                  II = 0
                  DO JN=0,NSMAX
                    DO JM=-JN,JN
                      IM = ABS(JM)
                      ISP = NDIM0G(IM)+(JN-IM)*2
                      IF(JM.LT.0) ISP = ISP + 1
                      II=II+1
                      ZFLD(ISP)=ZFPDAT(II)
                      IF(JM.EQ.0) ZFLD(ISP+1)=0.0
                    ENDDO
                  ENDDO
                ENDIF
              ENDIF

! Define tag that identify the field type

              IF(LL3D) THEN
                IF(IVAR.EQ.1) THEN
                  ITAG=MTAGDISTSP+333+1 
                ELSE
                  ITAG=MTAGDISTSP+333+2 
                ENDIF
              ELSEIF(LL2D) THEN
                ITAG=MTAGDISTSP+222
              ELSE
                ITAG=MTAGDISTSP+111
              ENDIF

! Send spectral fields to processors

              IF (LL3D.OR.LL2D) THEN
                DO JA=1,NPROCA
                  ILEN = NPOSSP(JA+1)-NPOSSP(JA)
                  IF(ILEN.GT.0) THEN
                    IF(JA.NE.IOMASTER) THEN
                      CALL MPE_SEND(ZFLD(NPOSSP(JA)),ILEN,MREALT,
     &                              NPRCIDS(JA),ITAG,0,0,0,IERR)
                      IF( IERR.LT.0 )THEN
                        CALL ABOR1(' SUSPECB : ERROR IN MPE_SEND')
                      ENDIF
                    ENDIF
                  ENDIF
                ENDDO
              ENDIF

! Send tag to indicate no more fields

              IF(NPROC.GT.1.AND.JFLD.EQ.IFIELD) THEN
                DO JA=1,NPROCA
                  IF(JA.NE.IOMASTER) THEN
                    CALL MPE_SEND(ZDUMMY,1,MREALT,NPRCIDS(JA),ITAILTAG,
     &                            0,0,0,IERR)
                    IF( IERR.LT.0 )THEN
                      CALL ABOR1(' SUSPECB : ERROR IN MPE_SEND')
                    ENDIF
                  ENDIF
                ENDDO
              ENDIF
            ENDIF

! All PE's receive spectral fields from IOMASTER

            IF( NSPEC2.GT.0 )THEN
              IF( MYPROC.NE.IOMASTER ) THEN
                CALL MPE_RECV(ZFLD,NSPEC2,MREALT,NPRCIDS(IRCV),-1,0,
     &                      0,0,ILEN,ISENDER,ITAGR,IERR)
                IF( IERR.LT.0 )THEN
                  CALL ABOR1(' SUSPECB : ERROR IN MPE_RECV')
                ENDIF
                IF (ITAGR.EQ.ITAILTAG) GOTO 999
                IF( ILEN.NE.NSPEC2 )THEN
                  CALL ABOR1(' SUSPECB: INVALID RECEIVE MESSAGE LENGTH')
                ENDIF
              ELSE
                ITAGR=ITAG
              ENDIF

              ILEVEL=1
              IF (ITAGR.EQ.MTAGDISTSP+333+1) THEN
                DO JJ=1,NSPEC2
!                 Relative Vorticity
                  PSPVOR(ILEVEL,JJ)=ZFLD(JJ)
                ENDDO
              ELSEIF (ITAGR.EQ.MTAGDISTSP+333+2) THEN
                DO JJ=1,NSPEC2
!                 Divergence
                  PSPDIV(ILEVEL,JJ)=ZFLD(JJ)
                ENDDO
              ELSEIF (ITAGR.EQ.MTAGDISTSP+222) THEN
                DO JJ=1,NSPEC2
!                 Pressure
                  PSPSP(JJ)=ZFLD(JJ)
                ENDDO
              ELSEIF (ITAGR.EQ.MTAGDISTSP+111) THEN
!   Do Nothing for this field
              ELSE
                CALL ABOR1('SUSPECB: INVALID MESSAGE PASSING TAG')
              ENDIF
            ENDIF
          ENDDO

          IF (MYPROC.EQ.IOMASTER) THEN
            CALL PBCLOSE(IUNITSH,IRET)
            IF(IRET.NE.0) THEN
              WRITE(NULOUT,'(A,I2)')
     &         'SUSPECB: PROBLEM IN PBCLOSE, IRET=',IRET
              CALL ABOR1('SUSPECB: PROBLEM IN PBCLOSE')
            ENDIF   
          ENDIF   

!          Security if N2DINI>3
        ELSE
          CALL ABOR1(' INVALID VALUE FOR N2DINI')
        ENDIF
 999    CONTINUE


!     ------------------------------------------------------------------

!*       2.    BAROTROPIC VORTICITY MODEL (reset D and Phi to 0.)
!              --------------------------------------------------

        IF((NCONF.EQ.202).OR.(NCONF.EQ.122).OR.(NCONF.EQ.322).OR.
     &       (NCONF.EQ.422).OR.(NCONF.EQ.522).OR.(NCONF.EQ.622).OR.
     &       (NCONF.EQ.822)) THEN
          DO JJ=1,NSPEC2
            PSPDIV(1,JJ)=0.
!           PSPSP(JJ)=0.
          ENDDO
        ENDIF

!     ------------------------------------------------------------------

!*       4.    GRAVITY WAVE MODEL
!              ------------------

      ELSEIF((NCONF.EQ.203).OR.(NCONF.EQ.123).OR.(NCONF.EQ.323).OR.
     &       (NCONF.EQ.423).OR.(NCONF.EQ.523).OR.(NCONF.EQ.623).OR.
     &       (NCONF.EQ.823)) THEN

        IF (N2DINI.EQ.1) THEN
          WRITE(NULOUT,*) 'SUSPECB: INITIALIZE GRAV.WAVE. MODEL WITH ',
     &        'ANALYTIC WAVE'
          IN=4
          IM=3
          IF (MYSETA.EQ.NPROCM(0)) THEN
            PSPSP(NASM0(0))=1.E5
          ENDIF
          IF (MYSETA.EQ.NPROCM(IM)) THEN
            PSPSP(NASM0(IM)+(IN-IM)*2)=1.E3
            PSPDIV(1,NASM0(IM)+(IN-IM)*2)=1.E-6
          ENDIF
        ELSE
          WRITE(NULOUT,*) 'BAD VALUE FOR N2DINI. THE INITIALIZATION',
     &     'OF GRAVITY WAVE MODEL WITH REAL DATA IS NOT CODED.'
          CALL ABOR1('SUSPECB: ABOR1 CALLED')
        ENDIF

!     ------------------------------------------------------------------

      ELSE
        CALL ABOR1('UNKNOWN 2D CONFIGURATION')
      ENDIF

      RETURN
      END SUBROUTINE SUSPECB

