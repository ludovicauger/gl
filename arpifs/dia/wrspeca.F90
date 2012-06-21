SUBROUTINE WRSPECA(KUNIT,PSPVOR,PSPDIV,PSPT,PSPQ,PSPW,PSPS,PSPSV,&
                  &PSPSP,PSPOR,PSPSPD,PSPSVD,PSPVDAUX,PSPO3,&
		  &PSPUB,PSPVB,PSP5SP)


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT   ,NSCRTCH
USE YOMOP    , ONLY : CNMCA
USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NFPASS   ,NFLSUR   ,NSPEC2G  ,&
           &NSPEC2   ,LSPQ     ,LSPL     ,LSPI     ,LSPA     ,LSPO3    ,&
           &NSEFRE   ,NS3D
USE YOMLAP   , ONLY : NVALUE   ,RLAPIN   ,RLAPDI
USE YOMCT0   , ONLY : NPROC    ,LNHDYN   ,LELAM    ,NPRTRV   ,NCONF    ,&
           &NPRTRW
USE YOMDYN   , ONLY : SIDELP
USE YOMMP    , ONLY : MYPROC   ,MYSETV   ,NSTROUT  ,NPTRLL   ,NBSETLEV ,&
           &NBSETSP  ,MYSETW   ,MYLEVS
USE YOMMPG   , ONLY : NPOSSP
USE YOMAFN   , ONLY : TFP_SP   ,TFP_FIS  ,TFP_T    ,TFP_Q    ,TFP_W    ,&
           &TFP_S    ,TFP_SCVA ,TFP_PSI  ,TFP_KHI  ,TFP_PD   ,TFP_VD   ,&
           &TFP_O3MX
USE YOMVAR   , ONLY : LTWGRA
USE YOMSENS  , ONLY : LGRVOL
USE YOMGEM   , ONLY : NGPTOT   ,VP00

#ifdef DOC

!**** *WRSPECA*  - Write the spectral fields to FA (Arpege or Aladin)

!     Purpose.
!     --------
!         Write the spectral fields of the model to ARPEGE ALADIN file.

!**   Interface.
!     ----------
!        *CALL* *WRSPECA(.....)*

!        Explicit arguments :
!        --------------------
!        KUNIT : file logical unit number
!        PSPVOR etc. - spectral fields

!        Implicit arguments :
!        --------------------
!        See modules above.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        ABOR1
!        FANOUV
!        FAIRNO
!        FAISAN
!        FACOND
!        SPREORD
!        DIWRSPE0
!        SUMPIOH

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17


!     Author.
!     -------
!        Stjepan IVATEK-SAHDAN and Ryad El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 01-04-17 from suspeca
!        Modified 02-03-08 C. Fischer - rescaling of new NH variables
!        Modified 02-09-30 P. Smolikova - rescaling of d4 in NH
!        O.Spaniel    : 03-04-15 cleaning-see interface wrspeca.h
!    R. El Khatib : 03-04-17 Cleanups
!        Modified 03-05-01 A. Bogatchev - check sizes and gnhpdvdconv
!     ----------------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KUNIT
REAL_B,    INTENT(IN) :: PSPVOR(:,:),PSPDIV(:,:)
REAL_B,    INTENT(IN) :: PSPT  (:,:),PSPQ  (:,:)
REAL_B,    INTENT(IN) :: PSPW  (:,:),PSPS  (:,:)
REAL_B,    INTENT(IN) :: PSPSPD(:,:),PSPSVD(:,:)
REAL_B,    INTENT(IN) :: PSPVDAUX(:,:)
REAL_B,    INTENT(IN) :: PSPSV (:,:,:)
REAL_B,    INTENT(IN) :: PSPO3 (:,:)
REAL_B,    INTENT(IN) :: PSPSP (:),PSPOR(:),PSP5SP(:)
REAL_B,    INTENT(IN) :: PSPUB (:),PSPVB(:)

!     IFLDSPG: total number of fields to read
!     IFLDSCH: number of fields in each chunk
!     ICHUNKS: number of chunks of fields
!     ICHOFF : chunk offset for fields
!     INFD   : number of fields in the current chunk for each processor
!     IFLDOFF: fields offset after distribution among NSTROUT procs.
!     CLPREF : prefix of fields to read 
!     CLSUFF : suffix of fields to read
!     ILEVG  : global level of fields to read
!     ILEVL  : local level of fields to send/receive
!     IVSET  : vertical set each field belongs (for 2nd level of distribution)
!     IVDIS  : vertical set corresponding to each chunk
!     IFLDG  : field index in global arrays
!     ZDATA  : a spectral field written to file
!     ZSPBUF : a chunk of of spectral buffer fields to distribute ; 
!              NB : while receiving, ZSPBUF contains global spectra ; 
!                   while sending, it contain local spectra
!     ISPOFF : offset of spectral coefficient
!     JACTION: action : 0 to read and send ; 1 to receive.
!     CLU    : local name for wind, component along x axis
!     CLV    : local name for wind, component along y axis
!     CLNOMA : name of fields to write out
!     ILNOMA : length of the names of fields to write out
!     ZVALCO : packed fields to write out
!     ILONGD : length of the packed fields to write out
!     IMASK  : Binary mask to communicate packed fields+name
!     ISIZPK : dimension of a field for packing

INTEGER_M :: IFLDSPG, ICHUNKS, JCH, ICHOFF, IPT, JV, JVAR, JSP, ISPOFF
INTEGER_M :: JFLD, IFLDG, JACTION, IRECV, ISEND, JROC, ISIZPK, INIMES
INTEGER_M :: INGRIB, INBPDG, INBCSP, ISTRON, IPUILA, IDMOPL, INGRIG
INTEGER_M :: INFD(NPROC), IFLDOFF(NPROC), IREP,I3DINI, INBARP, INBARI, ITAG
INTEGER_M :: IUNTIN
LOGICAL   :: LLCOSP = .TRUE.
LOGICAL   :: LLFILE_TO_MODEL = .FALSE.
LOGICAL   :: LLINOR, LLERFA, LLIMST 
CHARACTER*12 :: CLU, CLV
CHARACTER*16 :: CLFILE
CHARACTER*6  :: CLSTTU
REAL_B    :: ZMAX, ZMIN, ZAVE, ZWGHT(NFLEVL)

INTEGER_M,    ALLOCATABLE :: ILEVG (:), IVSET (:), ILEVL (:), IVDIS(:) 
INTEGER_M,    ALLOCATABLE :: ILEVG2(:), IVSET2(:), ILEVL2(:), IFLDSCH(:)
INTEGER_M,    ALLOCATABLE :: ILNOMA(:), ILONGD(:), IMASK(:)
CHARACTER*4,  ALLOCATABLE :: CLPREF(:), CLPREF2(:)
CHARACTER*12, ALLOCATABLE :: CLSUFF(:), CLSUFF2(:)
CHARACTER*16, ALLOCATABLE :: CLNOMA(:)
REAL_B ,      ALLOCATABLE :: ZSPBUF(:,:), ZSPU(:,:), ZSPV(:,:), ZDATA(:)
REAL_B ,      ALLOCATABLE :: ZVALCO(:,:)
REAL_B ,      ALLOCATABLE :: ZSPBUFTSP(:),ZGDSP(:),ZGD5SP(:)
REAL_B ,      ALLOCATABLE :: ZSPSPD(:,:),ZSPSVD(:,:)
REAL_B ,      ALLOCATABLE :: ZSPVDAUX(:,:)
INTERFACE
#include "evduvgeo.h"
END INTERFACE

!      -----------------------------------------------------------

I3DINI=0
LLINOR = .TRUE.

IF (MYPROC <= NSTROUT) THEN
  ALLOCATE(ZDATA(NSEFRE))
ENDIF

!*       0. PRE-CONDITIONMENT OF WIND FOR ALADIN
!           ------------------------------------

!        0.1 Compute geographical wind from Vorticity, Divergence & mean wind

IF (LELAM) THEN
  ALLOCATE(ZSPU(NFLSUR,NSPEC2))
  ALLOCATE(ZSPV(NFLSUR,NSPEC2))
  WRITE (NULOUT,*)' WRSPECA : VOR,DIV + MEAN U,V --> U.GEO,V.GEO '
  WRITE (NULOUT,*)' WRSPECA : ',NFLSUR,NFLEVL,NFLEVG,nspec2
  WRITE (NULOUT,*)' WRSPECA : PSPVOR ',SIZE(PSPVOR),SHAPE(PSPVOR)
  WRITE (NULOUT,*)' WRSPECA : PSPDIV ',SIZE(PSPDIV),SHAPE(PSPDIV)
  WRITE (NULOUT,*)' SUSPECA : PSPDIV ',SIZE(PSPUB),SHAPE(PSPUB)
  CALL EVDUVGEO(PSPVOR,PSPDIV,PSPUB,PSPVB,ZSPU,ZSPV)
ENDIF

!        0.2. Scale NH variables

IF ( LNHDYN ) THEN
  ALLOCATE(ZSPSPD(NFLSUR,NSPEC2))
  ALLOCATE(ZSPSVD(NFLSUR,NSPEC2))
  ALLOCATE(ZSPVDAUX(NFLSUR,NSPEC2))

! * copy to avoid overwriting
  ZSPSPD(:,:)=PSPSPD(:,:)
  ZSPSVD(:,:)=PSPSVD(:,:)
  ZSPVDAUX(:,:)=PSPVDAUX(:,:)

  CALL GNHPDVDCONV(PSPSP,PSPT,PSPVOR,PSPDIV,ZSPSPD,ZSPSVD,&
                   &ZSPVDAUX,PSPQ,PSPW,PSPS,.TRUE.)

ENDIF


!*       1. FIND NUMBER OF FIELDS TO WRITE TO FILE
!           --------------------------------------

!        1.2 Count fields

IFLDSPG=0
! Orography :
IF (LLINOR) THEN
  IFLDSPG=IFLDSPG+1
ENDIF
! Ps and 3D fields :
IF (I3DINI == 0) THEN
  IFLDSPG = IFLDSPG + 1 + NS3D*NFLEVG
ENDIF

!*       2. WRITE TO FILE
!           -------------

IF (IFLDSPG > 0) THEN

!        2.1 Setup various local variables related to file

  CLU='WIND.U.PHYS'
  CLV='WIND.V.PHYS'
  ALLOCATE(CLPREF(IFLDSPG),CLSUFF(IFLDSPG),ILEVG (IFLDSPG))
  ALLOCATE(ILEVL(IFLDSPG),IVSET (IFLDSPG))
  IPT=0

! Orography :
  IF (LLINOR) THEN
    IF (IPT+1 > IFLDSPG) THEN
      CALL ABOR1('WRSPECA : INTERNAL ERROR IN SETUP OF FIELDS')
    ELSE
      IPT=IPT+1
      CLPREF(IPT)=TFP_FIS%CLNAME(1:4)
      ILEVG (IPT)=0
      ILEVL (IPT)=0
      CLSUFF(IPT)=TFP_FIS%CLNAME(5:)
      IVSET (IPT)=NBSETSP
    ENDIF
  ENDIF

! Ps and 3D fields :
  IF (I3DINI == 0) THEN
    IF (IPT+1 > IFLDSPG) THEN
      CALL ABOR1('WRSPECA : INTERNAL ERROR IN SETUP OF FIELDS')
    ELSE
      IPT=IPT+1
      CLPREF(IPT)=TFP_SP%CLNAME(1:4)
      ILEVG (IPT)=0
      ILEVL (IPT)=0
      CLSUFF(IPT)=TFP_SP%CLNAME(5:)
      IVSET (IPT)=NBSETSP
    ENDIF
    IF (NS3D > 0) THEN
      CLPREF(IPT+1:)='S   '
      DO JFLD=IPT+1, IFLDSPG
        ILEVG (JFLD) = MOD(JFLD-(IPT+1),NFLEVG) + 1
        IVSET (JFLD) = NBSETLEV(ILEVG(JFLD))
        ILEVL (JFLD) = ILEVG(JFLD)-NPTRLL(IVSET(JFLD))+1 
      ENDDO 
!   Psi & Khi or U & V :
      IF (IPT+2*NFLEVG > IFLDSPG) THEN
        CALL ABOR1('WRSPECA : INTERNAL ERROR IN SETUP OF FIELDS')
      ELSE
        IF (LELAM) THEN
          CLSUFF(IPT+1:IPT+NFLEVG)=CLU
          CLSUFF(IPT+NFLEVG+1:IPT+2*NFLEVG)=CLV
        ELSE
          CLSUFF(IPT+1:IPT+NFLEVG)=TFP_PSI%CLNAME(1:12)
          CLSUFF(IPT+NFLEVG+1:IPT+2*NFLEVG)=TFP_KHI%CLNAME(1:12)
        ENDIF
        IPT=IPT+2*NFLEVG
      ENDIF
!   Temperature :
      IF (IPT+NFLEVG > IFLDSPG) THEN
        CALL ABOR1('WRSPECA : INTERNAL ERROR IN SETUP OF FIELDS')
      ELSE
        CLSUFF(IPT+1:IPT+NFLEVG)=TFP_T%CLNAME(1:12)
        IPT=IPT+NFLEVG
      ENDIF
  !   Humidity :
      IF (LSPQ) THEN
        IF (IPT+NFLEVG > IFLDSPG) THEN
          CALL ABOR1('WRSPECA : INTERNAL ERROR IN SETUP OF FIELDS')
        ELSE
          CLSUFF(IPT+1:IPT+NFLEVG)=TFP_Q%CLNAME(1:12)
          IPT=IPT+NFLEVG
        ENDIF
      ENDIF
!   Liquid water :
      IF (LSPL) THEN
        IF (IPT+NFLEVG > IFLDSPG) THEN
          CALL ABOR1('WRSPECA : INTERNAL ERROR IN SETUP OF FIELDS')
        ELSE
          CLSUFF(IPT+1:IPT+NFLEVG)=TFP_W%CLNAME(1:12)
          IPT=IPT+NFLEVG
        ENDIF
      ENDIF
!   Ice :
      IF (LSPI) THEN
        IF (IPT+NFLEVG > IFLDSPG) THEN
          CALL ABOR1('WRSPECA : INTERNAL ERROR IN SETUP OF FIELDS')
        ELSE
          CLSUFF(IPT+1:IPT+NFLEVG)=TFP_S%CLNAME(1:12)
          IPT=IPT+NFLEVG
        ENDIF
      ENDIF
!   Pressure departure & Vertical divergence:
      IF (LNHDYN) THEN
        IF (IPT+2*NFLEVG > IFLDSPG) THEN
          CALL ABOR1('WRSPECA : INTERNAL ERROR IN SETUP OF FIELDS')
        ELSE
          CLSUFF(IPT+1:IPT+NFLEVG)=TFP_PD%CLNAME(1:12)
          CLSUFF(IPT+NFLEVG+1:IPT+2*NFLEVG)=TFP_VD%CLNAME(1:12)
          IPT=IPT+2*NFLEVG
        ENDIF
      ENDIF
!   Passive scalars :
      DO JVAR=1,NFPASS
        IF (IPT+NFLEVG > IFLDSPG) THEN
          CALL ABOR1('WRSPECA : INTERNAL ERROR IN SETUP OF FIELDS')
        ELSE
          CLSUFF(IPT+1:IPT+NFLEVG)=TFP_SCVA(JVAR)%CLNAME(1:12)
          IPT=IPT+NFLEVG
        ENDIF
      ENDDO
!   Ozone :
      IF (LSPO3) THEN
        IF (IPT+NFLEVG > IFLDSPG) THEN
          CALL ABOR1('WRSPECA : INTERNAL ERROR IN SETUP OF FIELDS')
        ELSE
          CLSUFF(IPT+1:IPT+NFLEVG)=TFP_O3MX%CLNAME(1:12)
          IPT=IPT+NFLEVG
        ENDIF
      ENDIF
    ENDIF
  ENDIF

  IF (IPT.NE.IFLDSPG) THEN
    CALL ABOR1('WRSPECA : FIELDS DESCRIPTORS ARE UNCOMPLETE !')
  ENDIF 

!        2.2 Setup chunks of fields

! Within a chunk, all fields must belong to the same V-set
  IF (NPROC > 1) THEN
!   Spare communications
    ICHUNKS=NPRTRV
    ALLOCATE(IFLDSCH(NPRTRV),IVDIS(NPRTRV))
    IF (NPRTRV > 1) THEN
!     Reorder descriptors array and count the number of fields per chunk
      ALLOCATE(CLPREF2(IFLDSPG)) ; CLPREF2(:)=CLPREF(:)
      ALLOCATE(CLSUFF2(IFLDSPG)) ; CLSUFF2(:)=CLSUFF(:)
      ALLOCATE(ILEVG2 (IFLDSPG)) ; ILEVG2 (:)=ILEVG (:)
      ALLOCATE(ILEVL2 (IFLDSPG)) ; ILEVL2 (:)=ILEVL (:)
      ALLOCATE(IVSET2 (IFLDSPG)) ; IVSET2 (:)=IVSET (:)
      IFLDG=0
      DO JV=1, NPRTRV
        IVDIS(JV)=JV
        IFLDSCH(JV)=0
        DO JFLD=1, IFLDSPG
          IF (IVSET2(JFLD) == JV) THEN
            IFLDG=IFLDG+1
            CLPREF(IFLDG)=CLPREF2(JFLD)
            CLSUFF(IFLDG)=CLSUFF2(JFLD)
            ILEVG (IFLDG)=ILEVG2 (JFLD)
            ILEVL (IFLDG)=ILEVL2 (JFLD)
            IVSET (IFLDG)=IVSET2 (JFLD)
            IFLDSCH(JV)=IFLDSCH(JV)+1
          ENDIF
        ENDDO
      ENDDO
      DEALLOCATE(CLPREF2)
      DEALLOCATE(CLSUFF2)
      DEALLOCATE(ILEVG2 )
      DEALLOCATE(ILEVL2 )
      DEALLOCATE(IVSET2 )
    ELSE
      IFLDSCH(:)=IFLDSPG
      IVDIS(:)=1
    ENDIF
    ISEND=0
    IRECV=1
  ELSE
!   Spare memory
    ICHUNKS=IFLDSPG
    ALLOCATE(IFLDSCH(ICHUNKS),IVDIS(ICHUNKS))
    IFLDSCH(:)=1
    IVDIS(:)=1
    ISEND=1
    IRECV=1
  ENDIF

  ISIZPK=NSEFRE+2 ! Overdimension enables to write non-packed data

!        2.3 Distribute and write data

  DO JACTION=ISEND,IRECV
  
    ICHOFF=0
  
    DO JCH=1, ICHUNKS
  
!*         2.3.1 Setup distribution among I/O processors

      CALL SUMPIOH(IFLDSCH(JCH),NPROC,NSTROUT,INFD,IFLDOFF)

      IF (JACTION == IRECV .AND. INFD(MYPROC) > 0) THEN
        ALLOCATE(ZSPBUF(NSPEC2G,INFD(MYPROC)))
      ENDIF

!*         2.3.3 Processors resume the spectral buffer (and possibly send)

      IF (IVDIS(JCH) == MYSETV) THEN

!       Action because we are the proper V-set (actual sending)
        DO JROC=1, NSTROUT
          IF (JACTION == ISEND .AND. JROC /= MYPROC) THEN     
!           I prepare to send to the others :
            ISPOFF=0
            ALLOCATE(ZSPBUF(NSPEC2,INFD(JROC)))
          ELSEIF (JACTION == IRECV .AND. JROC == MYPROC) THEN
!           I prepare to fill my own buffer :
            ISPOFF=NPOSSP(MYSETW)-1
          ELSE 
            CYCLE
          ENDIF
          DO JFLD=1,INFD(JROC)
            IFLDG=ICHOFF+IFLDOFF(JROC)+JFLD
            IF     (CLSUFF(IFLDG) == TFP_FIS%CLNAME(5:)) THEN
!             Orography :
              DO JSP=1,NSPEC2
                ZSPBUF(JSP+ISPOFF,JFLD)=PSPOR(JSP)
              ENDDO
            ELSEIF (CLSUFF(IFLDG) == TFP_SP%CLNAME(5:)) THEN
!             Surface pressure :
              IF (LTWGRA) THEN
!               Write gradient w.r.t. surface pressure dJ/dps=dJ/(ps.dLogps)
                WRITE(NULOUT,*) ' CONVERTING GRAD/LOGSP INTO GRAD/SP'
                ALLOCATE(ZSPBUFTSP(NSPEC2),ZGDSP(NGPTOT),ZGD5SP(NGPTOT))
                ZSPBUFTSP(1:NSPEC2)=PSPSP(1:NSPEC2)
                IF (LELAM) THEN
                  CALL ESPEREE(1,1,ZSPBUFTSP,ZGDSP)
                ELSE
                  CALL SPEREE(1,1,ZSPBUFTSP,ZGDSP)
                ENDIF
                IF (NCONF/100 /= 1) THEN
                  ZSPBUFTSP(1:NSPEC2)=PSP5SP(1:NSPEC2)
                  IF (LELAM) THEN
                    CALL ESPEREE(1,1,ZSPBUFTSP,ZGD5SP)
                  ELSE
                    CALL SPEREE(1,1,ZSPBUFTSP,ZGD5SP)
                  ENDIF
                ELSE
!                 In variational, PSP5SP is corrupted by COSJC and COSJG
!                 Use approximate Ps=1015hPa
                  ZGD5SP(1:NGPTOT)=LOG(VP00)
                ENDIF
                ZGDSP(1:NGPTOT)=ZGDSP(1:NGPTOT)/EXP(ZGD5SP(1:NGPTOT))
                IF (LELAM) THEN
                  CALL EREESPE(1,1,ZSPBUFTSP,ZGDSP)
                ELSE
                  CALL REESPE(1,1,ZSPBUFTSP,ZGDSP)
                ENDIF
                DO JSP=1,NSPEC2
                  ZSPBUF(JSP+ISPOFF,JFLD)=ZSPBUFTSP(JSP)
                ENDDO
                DEALLOCATE(ZSPBUFTSP,ZGDSP,ZGD5SP)
              ELSE
                DO JSP=1,NSPEC2
                  ZSPBUF(JSP+ISPOFF,JFLD)=PSPSP(JSP)
                ENDDO
              ENDIF
              DO JSP=1,NSPEC2
                ZSPBUF(JSP+ISPOFF,JFLD)=PSPSP(JSP)
              ENDDO
            ELSEIF (CLSUFF(IFLDG) == CLU      ) THEN
!             Wind/x momentum
              DO JSP=1,NSPEC2
                ZSPBUF(JSP+ISPOFF,JFLD)=ZSPU(ILEVL(IFLDG),JSP)
              ENDDO
            ELSEIF (CLSUFF(IFLDG) == CLV      ) THEN
!             Wind/y momentum :
              DO JSP=1,NSPEC2
                ZSPBUF(JSP+ISPOFF,JFLD)=ZSPV(ILEVL(IFLDG),JSP)
              ENDDO
            ELSEIF (CLSUFF(IFLDG) == TFP_PSI%CLNAME(1:12)) THEN
!             Psi : 
              IF (LTWGRA) THEN
                IF (LGRVOL) THEN
                  ZWGHT(1:NFLEVL)=_ONE_/SIDELP(MYLEVS(1:NFLEVL))
                ELSE
                  ZWGHT(1:NFLEVL)=_ONE_
                ENDIF
                DO JSP=1,NSPEC2
                  ZSPBUF(JSP+ISPOFF,JFLD)=&
                   &PSPDIV(ILEVL(IFLDG),JSP)*RLAPDI(NVALUE(JSP))*&
                   &ZWGHT(ILEVL(IFLDG))
                ENDDO
              ELSE
                DO JSP=1,NSPEC2
                  ZSPBUF(JSP+ISPOFF,JFLD)=&
                   &PSPDIV(ILEVL(IFLDG),JSP)*RLAPIN(NVALUE(JSP))
                ENDDO
              ENDIF
            ELSEIF (CLSUFF(IFLDG) == TFP_KHI%CLNAME(1:12)) THEN
!             Khi :
              DO JSP=1,NSPEC2
                ZSPBUF(JSP+ISPOFF,JFLD)=&
                 &PSPVOR(ILEVL(IFLDG),JSP)*RLAPIN(NVALUE(JSP))
              ENDDO
            ELSEIF (CLSUFF(IFLDG) == TFP_T%CLNAME(1:12)) THEN
!             Temperature :
              DO JSP=1,NSPEC2
                ZSPBUF(JSP+ISPOFF,JFLD)=PSPT(ILEVL(IFLDG),JSP)
              ENDDO
            ELSEIF (CLSUFF(IFLDG) == TFP_Q%CLNAME(1:12)) THEN
!             Humidity :
              DO JSP=1,NSPEC2
                ZSPBUF(JSP+ISPOFF,JFLD)=PSPQ(ILEVL(IFLDG),JSP)
              ENDDO
            ELSEIF (CLSUFF(IFLDG) == TFP_W%CLNAME(1:12)) THEN
!             Liquid water :
              DO JSP=1,NSPEC2
                ZSPBUF(JSP+ISPOFF,JFLD)=PSPW(ILEVL(IFLDG),JSP)
              ENDDO
            ELSEIF (CLSUFF(IFLDG) == TFP_S%CLNAME(1:12)) THEN
!             Ice :
              DO JSP=1,NSPEC2
                ZSPBUF(JSP+ISPOFF,JFLD)=PSPS(ILEVL(IFLDG),JSP)
              ENDDO
            ELSEIF (CLSUFF(IFLDG) == TFP_PD%CLNAME(1:12)) THEN
!             NH Pressure departure :
              DO JSP=1,NSPEC2
                ZSPBUF(JSP+ISPOFF,JFLD)=ZSPSPD(ILEVL(IFLDG),JSP)
              ENDDO
            ELSEIF (CLSUFF(IFLDG) == TFP_VD%CLNAME(1:12)) THEN
!             NH vertical divergence :
              DO JSP=1,NSPEC2
                ZSPBUF(JSP+ISPOFF,JFLD)=ZSPSVD(ILEVL(IFLDG),JSP)
              ENDDO
            ELSEIF (CLSUFF(IFLDG) == TFP_O3MX%CLNAME(1:12) .AND. LSPO3) THEN
!             Ozone :
              DO JSP=1,NSPEC2
                ZSPBUF(JSP+ISPOFF,JFLD)=PSPO3(ILEVL(IFLDG),JSP)
              ENDDO
            ELSE
!             Passive scalars :
              DO JVAR=1,NFPASS
                IF (CLSUFF(IFLDG) == TFP_SCVA(JVAR)%CLNAME(1:12)) THEN
                  DO JSP=1,NSPEC2
                    ZSPBUF(JSP+ISPOFF,JFLD)=PSPSV(ILEVL(IFLDG),JSP,JVAR)
                  ENDDO
                ENDIF
              ENDDO
            ENDIF
          ENDDO
          IF (JACTION == ISEND .AND. JROC /= MYPROC) THEN     
!           I send : 
            CALL DIWRSPE0(JROC,IVDIS(JCH),JCH,ISEND,NSPEC2,INFD(JROC),NPOSSP,&
             &NPRTRW,ZSPBUF)
            DEALLOCATE(ZSPBUF)
          ELSEIF (JACTION == IRECV .AND. JROC == MYPROC) THEN
!           My part of buffer is filled :
            EXIT
          ENDIF
        ENDDO

      ENDIF

      IF (JACTION == IRECV .AND. INFD(MYPROC) > 0) THEN     
     
!*      2.3.2 I/O processors receive and pack fields, then resend to processor #1
     
        IF (NPROC > 1) THEN
          CALL DIWRSPE0(MYPROC,IVDIS(JCH),JCH,IRECV,NSPEC2G,INFD(MYPROC),&
           &NPOSSP,NPRTRW,ZSPBUF)
        ENDIF

        IF (MYPROC /= 1) THEN
          INIMES=1
          INBARI=0
          INBARP=INFD(MYPROC)
          LLERFA=.TRUE.
          LLIMST=.TRUE.
          CLSTTU='NEW'
          IUNTIN=NSCRTCH
          CALL FANOUV(IREP,IUNTIN,.FALSE.,CLFILE,CLSTTU,LLERFA,LLIMST,INIMES,&
           &INBARP,INBARI,CNMCA)
        ELSE
          IUNTIN=KUNIT
        ENDIF

        ALLOCATE(CLNOMA(INFD(MYPROC)),ILNOMA(INFD(MYPROC)),&
         &ILONGD(INFD(MYPROC)))
        ALLOCATE(ZVALCO(ISIZPK,INFD(MYPROC)))
        DO JFLD=1,INFD(MYPROC)
          CALL SPREORD(1,ZDATA,ZSPBUF(1,JFLD),LLFILE_TO_MODEL)
          IFLDG=ICHOFF+IFLDOFF(MYPROC)+JFLD
          IF (TRIM(CLPREF(IFLDG))//CLSUFF(IFLDG) == TFP_FIS%CLNAME) THEN
!           Do not pack surface geopotential             
            CALL FAVEUR(IREP,IUNTIN,INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,IDMOPL)
            INGRIG=0
            CALL FAGOTE(IREP,IUNTIN,INGRIG,INBPDG,INBCSP,ISTRON,IPUILA,IDMOPL)
          ENDIF
          CALL FACOND(IREP,IUNTIN,CLPREF(IFLDG),ILEVG(IFLDG),CLSUFF(IFLDG),&
           &ZDATA,LLCOSP,CLNOMA(JFLD),ILNOMA(JFLD),ZVALCO(1,JFLD),&
           &ILONGD(JFLD))
          IF (TRIM(CLPREF(IFLDG))//CLSUFF(IFLDG) == TFP_FIS%CLNAME) THEN
!           Reset packing after the treatment of surface geopotential           
            CALL FAGOTE(IREP,IUNTIN,INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,IDMOPL)
          ENDIF
        ENDDO
        DEALLOCATE(ZSPBUF)

        IF (MYPROC /= 1) THEN
          CLSTTU='DELETE'
          CALL FAIRNO(IREP,IUNTIN,CLSTTU)
          ITAG=MYPROC+(JCH-1)*NPROC
          ALLOCATE(IMASK(INFD(MYPROC))) ; IMASK(:)=1
          CALL GATHFLNM(0,ITAG,INFD(MYPROC),1,CLNOMA,ILNOMA,ZVALCO,ILONGD,&
           &IMASK,ISIZPK,ZAVE,ZMIN,ZMAX,.FALSE.,1)
          DEALLOCATE(IMASK)
        ELSE 
          DO JFLD=1,INFD(MYPROC)
            CALL FAISAN(IREP,KUNIT,CLNOMA(JFLD)(1:ILNOMA(JFLD)),&
             &ZVALCO(1,JFLD),ILONGD(JFLD))
          ENDDO
        ENDIF

        DEALLOCATE(CLNOMA,ILNOMA,ILONGD)
        DEALLOCATE(ZVALCO)
         
      ENDIF
  
      ICHOFF=ICHOFF+IFLDSCH(JCH)

    ENDDO ! JCH

!   2.4 Processor #1 finally collects all fields from the other I/O processors

    IF (MYPROC == 1 .AND. NSTROUT > 1 .AND. JACTION == IRECV) THEN
      DO JCH=1, ICHUNKS
        CALL SUMPIOH(IFLDSCH(JCH),NPROC,NSTROUT,INFD,IFLDOFF)
        DO JROC=2, NSTROUT
          ALLOCATE(CLNOMA(INFD(JROC)),ILNOMA(INFD(JROC)),ILONGD(INFD(JROC)))
          ALLOCATE(ZVALCO(ISIZPK,INFD(JROC)))
          ITAG=JROC+(JCH-1)*NPROC
          ALLOCATE(IMASK(INFD(JROC)))
          CALL GATHFLNM(1,ITAG,INFD(JROC),1,CLNOMA,ILNOMA,ZVALCO,ILONGD,IMASK,&
           &ISIZPK,ZAVE,ZMIN,ZMAX,.FALSE.,1)
          DO JFLD=1,INFD(JROC)
            CALL FAISAN(IREP,KUNIT,CLNOMA(JFLD)(1:ILNOMA(JFLD)),&
             &ZVALCO(1,JFLD),ILONGD(JFLD))
          ENDDO
          DEALLOCATE(CLNOMA,ILNOMA,ILONGD)
          DEALLOCATE(ZVALCO)
          DEALLOCATE(IMASK)
        ENDDO
      ENDDO
    ENDIF

  ENDDO ! JACTION

!   2.4 Release descriptors

  DEALLOCATE(CLPREF,CLSUFF,ILEVG)
  DEALLOCATE(ILEVL,IVSET)
  DEALLOCATE(IFLDSCH,IVDIS)

ENDIF ! (IFLDSPG > 0)

!        2.1 Release conditionnally allocated arrays

IF (LELAM) THEN
  DEALLOCATE(ZSPU)
  DEALLOCATE(ZSPV)
ENDIF
IF ( LNHDYN ) THEN
  DEALLOCATE(ZSPSPD)
  DEALLOCATE(ZSPSVD)
  DEALLOCATE(ZSPVDAUX)
ENDIF

IF (MYPROC <= NSTROUT) THEN
  DEALLOCATE(ZDATA)
ENDIF

RETURN

END SUBROUTINE WRSPECA
