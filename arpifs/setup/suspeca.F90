SUBROUTINE SUSPECA(KFILE,LDATA,PSPVOR,PSPDIV,PSPT,PSPQ,PSPW,PSPS,PSPSV,&
                  &PSPSP,PSPOR,PSPSPD,PSPSVD,PSPO3,PSPUB,PSPVB,LDINOR)


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NFPASS   ,NFLSUR   ,NSPEC2G  ,&
           &NSPEC2   ,LSPQ     ,LSPL     ,LSPI     ,LSPA     ,LSPO3    ,&
           &NSEFRE   ,NS3D
USE YOMLAP   , ONLY : NVALUE   ,RLAPDI
USE YOMCT0   , ONLY : N3DINI   ,NPROC    ,LNHDYN   ,LELAM    ,NPRTRV   ,&
           &NPRTRW
USE YOMDYN   , ONLY : SITLAF   ,SIDPHI
USE YOMMP    , ONLY : MYPROC   ,MYSETV   ,NSTRIN   ,NPTRLL   ,NBSETLEV ,&
           &NBSETSP  ,MYSETW
USE YOMMPG   , ONLY : NPOSSP
USE YOMAFN   , ONLY : TFP_SP   ,TFP_FIS  ,TFP_T    ,TFP_Q    ,TFP_W    ,&
           &TFP_S    ,TFP_SCVA ,TFP_PSI  ,TFP_KHI  ,TFP_PD   ,TFP_VD   ,&
           &TFP_O3MX

#ifdef DOC

!**** *SUSPECA*  - Initialize the spectral fields from FA (Arpege or Aladin)

!     Purpose.
!     --------
!         Initialize the spectral fields of the model from ARPEGE ALADIN file.

!**   Interface.
!     ----------
!        *CALL* *SUSPECA(.....)*

!        Explicit arguments :
!        --------------------
!        KFILE : an indicator for which spectral file is to be read
!        LDATA : .TRUE. if data is returned from file
!        PSPVOR etc. - spectral fields
!        LDINOR - switch for initializing the orography

!        Implicit arguments :
!        --------------------
!        See modules above.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        ABOR1
!        OPENFA
!        FAIRME
!        FACILE
!        SPREORD
!        DISSPEC0
!        SUMPIOH

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17


!     Author.
!     -------
!        Ryad El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 99-04-23 (replacement of suspecasm/dm)
!    R. El Khatib : 00-02-17 Prints for blending
!        Modified by M. SZCZECH : 00-04-18: spectral thermodynamic ozon.
!        Modified by M. SZCZECH : 00-10-04: additional test for ozon 
!      R. El Khatib : 00-08-18 derived type
!     ----------------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER_M, INTENT(IN)  :: KFILE
LOGICAL,   INTENT(IN)  :: LDINOR
LOGICAL,   INTENT(OUT) :: LDATA
REAL_B,    INTENT(OUT) :: PSPVOR(NFLSUR,NSPEC2),PSPDIV(NFLSUR,NSPEC2)
REAL_B,    INTENT(OUT) :: PSPT  (NFLSUR,NSPEC2),PSPQ  (NFLSUR,NSPEC2)
REAL_B,    INTENT(OUT) :: PSPW  (NFLSUR,NSPEC2),PSPS  (NFLSUR,NSPEC2)
REAL_B,    INTENT(OUT) :: PSPSPD(NFLSUR,NSPEC2),PSPSVD(NFLSUR,NSPEC2)
REAL_B,    INTENT(OUT) :: PSPSV (NFLSUR,NSPEC2,NFPASS)
REAL_B,    INTENT(OUT) :: PSPO3 (NFLSUR,NSPEC2)
REAL_B,    INTENT(OUT) :: PSPSP (NSPEC2),PSPOR(NSPEC2)
REAL_B,    INTENT(OUT) :: PSPUB (NFLSUR),PSPVB(NFLSUR)

!     IFLDSPG: total number of fields to read
!     IFLDSCH: number of fields in each chunk
!     ICHUNKS: number of chunks of fields
!     ICHOFF : chunk offset for fields
!     INFD   : number of fields in the current chunk for each processor
!     IFLDOFF: fields offset after distribution among NSTRIN procs.
!     CLPREF : prefix of fields to read 
!     CLSUFF : suffix of fields to read
!     ILEVG  : global level of fields to read
!     ILEVL  : local level of fields to send/receive
!     IVSET  : vertical set each field belongs (for 2nd level of distribution)
!     IVDIS  : vertical set corresponding to each chunk
!     IFLDG  : field index in global arrays
!     ZDATA  : a spectral field read from file
!     ZSPBUF : a chunk of of spectral buffer fields to distribute ; 
!              NB : while sending, ZSPBUF contains global spectra ; 
!                   while receiving, it contain local spectra
!     ISPOFF : offset of spectral coefficient
!     JACTION: action : 0 to read and send ; 1 to receive.
!     CLU    : local name for wind, component along x axis
!     CLV    : local name for wind, component along y axis

INTEGER_M :: IFLDSPG, ICHUNKS, JCH, ICHOFF, IPT, JV, JVAR, JSP, ISPOFF, JSETW
INTEGER_M :: JFLD, IFLDG, JACTION, ISEND, IRECV, IDEB, IFIN, IINDEX, IPROC
INTEGER_M :: INFD(NPROC), IFLDOFF(NPROC), IREP, IUNTIN
INTEGER_M :: IDATEF(11)
LOGICAL   :: LLCOSP = .TRUE.
LOGICAL   :: LLFILE_TO_MODEL = .TRUE.
LOGICAL   :: LLINOR, LLSPOR
CHARACTER*12 :: CLU, CLV
CHARACTER*16 :: CLFIS

INTEGER_M,    ALLOCATABLE :: ILEVG (:), IVSET (:), ILEVL (:), IVDIS(:) 
INTEGER_M,    ALLOCATABLE :: ILEVG2(:), IVSET2(:), ILEVL2(:), IFLDSCH(:)
CHARACTER*4,  ALLOCATABLE :: CLPREF(:), CLPREF2(:)
CHARACTER*12, ALLOCATABLE :: CLSUFF(:), CLSUFF2(:)
REAL_B ,      ALLOCATABLE :: ZSPBUF(:,:), ZSPU(:,:), ZSPV(:,:), ZDATA(:)


INTERFACE
#include "euvgeovd.h"
#include "suspecg1.h"
END INTERFACE

!      -----------------------------------------------------------

! Temporarily fix : 
! the name 'SPECSURFGEOPOTENTIEL' is hard-coded because : 
! PROGRIB cannot read any field named 'SPECSURFGEOPOTENTIEL',
! so the name in namelist TFP_FIS is changed for PROGRIB to 
! 'INTSURFGEOPOTENTIEL' ; but then TFP_FIS cannot be used here.
CLFIS='SPECSURFGEOPOTEN'


!*       1. FIND NUMBER OF FIELDS TO READ FROM FILE
!           ---------------------------------------

!        1.1 Open file

IF (KFILE == 4) THEN
! All processors open the file to get the blending signal
  CALL OPENFA(KFILE,IUNTIN,IDEB,IFIN,IINDEX,IDATEF)
  LDATA = (IUNTIN > 0) 
  IF (LDATA) THEN
!   I/O processors start the task while the others close the file
    IF (MYPROC <= NSTRIN) THEN
      ALLOCATE(ZDATA(NSEFRE))
    ELSE
      CALL FAIRME(IREP,IUNTIN,'UNKNOWN')
    ENDIF   
  ELSE
    WRITE(NULOUT,*)' FILE FOR BLENDING IS MISSING !!'
    WRITE(NULOUT,*)' *** ABORT BLENDING ***'
  ENDIF
ELSE
  LDATA = .TRUE.
  IF (MYPROC <= NSTRIN) THEN
    CALL OPENFA(KFILE,IUNTIN,IDEB,IFIN,IINDEX,IDATEF)
    ALLOCATE(ZDATA(NSEFRE))
  ENDIF
ENDIF

!        1.2 Count fields

IFLDSPG=0
IF (LDATA) THEN
! Orography :
  IF (LDINOR) THEN
    IFLDSPG=IFLDSPG+1
  ENDIF
! Ps and 3D fields :
  IF (N3DINI == 0) THEN
    IFLDSPG = IFLDSPG + 1 + NS3D*NFLEVG
  ENDIF
ENDIF

!*       2. INITIALIZE FROM FILE
!           --------------------

IF (IFLDSPG > 0) THEN

!        2.0 Conditional allocations

  IF (LELAM) THEN
    ALLOCATE(ZSPU(NFLSUR,NSPEC2))
    ALLOCATE(ZSPV(NFLSUR,NSPEC2))
  ENDIF

!        2.1 Setup various local variables related to file

  CLU='WIND.U.PHYS'
  CLV='WIND.V.PHYS'
  ALLOCATE(CLPREF(IFLDSPG))
  ALLOCATE(CLSUFF(IFLDSPG))
  ALLOCATE(ILEVG (IFLDSPG))
  ALLOCATE(ILEVL (IFLDSPG))
  ALLOCATE(IVSET (IFLDSPG))
  IPT=0

  ! Orography :
  IF (LDINOR) THEN
    IF (IPT+1 > IFLDSPG) THEN
      CALL ABOR1('SUSPECA : INTERNAL ERROR IN SETUP OF FIELDS')
    ELSE
      IPT=IPT+1
      CLPREF(IPT)=CLFIS(1:4)
      ILEVG (IPT)=0
      ILEVL (IPT)=0
      CLSUFF(IPT)=CLFIS(5:)
      IVSET (IPT)=NBSETSP
    ENDIF
  ENDIF

  ! Ps and 3D fields :
  IF (N3DINI == 0) THEN
    IF (IPT+1 > IFLDSPG) THEN
      CALL ABOR1('SUSPECA : INTERNAL ERROR IN SETUP OF FIELDS')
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
        CALL ABOR1('SUSPECA : INTERNAL ERROR IN SETUP OF FIELDS')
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
        CALL ABOR1('SUSPECA : INTERNAL ERROR IN SETUP OF FIELDS')
      ELSE
        CLSUFF(IPT+1:IPT+NFLEVG)=TFP_T%CLNAME(1:12)
        IPT=IPT+NFLEVG
      ENDIF
  !   Humidity :
      IF (LSPQ) THEN
        IF (IPT+NFLEVG > IFLDSPG) THEN
          CALL ABOR1('SUSPECA : INTERNAL ERROR IN SETUP OF FIELDS')
        ELSE
          CLSUFF(IPT+1:IPT+NFLEVG)=TFP_Q%CLNAME(1:12)
          IPT=IPT+NFLEVG
        ENDIF
      ENDIF
  !   Liquid water :
      IF (LSPL) THEN
        IF (IPT+NFLEVG > IFLDSPG) THEN
          CALL ABOR1('SUSPECA : INTERNAL ERROR IN SETUP OF FIELDS')
        ELSE
          CLSUFF(IPT+1:IPT+NFLEVG)=TFP_W%CLNAME(1:12)
          IPT=IPT+NFLEVG
        ENDIF
      ENDIF
  !   Ice :
      IF (LSPI) THEN
        IF (IPT+NFLEVG > IFLDSPG) THEN
          CALL ABOR1('SUSPECA : INTERNAL ERROR IN SETUP OF FIELDS')
        ELSE
          CLSUFF(IPT+1:IPT+NFLEVG)=TFP_S%CLNAME(1:12)
          IPT=IPT+NFLEVG
        ENDIF
      ENDIF
  !   Pressure departure & Vertical divergence:
      IF (LNHDYN) THEN
        IF (IPT+2*NFLEVG > IFLDSPG) THEN
          CALL ABOR1('SUSPECA : INTERNAL ERROR IN SETUP OF FIELDS')
        ELSE
          CLSUFF(IPT+1:IPT+NFLEVG)=TFP_PD%CLNAME(1:12)
          CLSUFF(IPT+NFLEVG+1:IPT+2*NFLEVG)=TFP_VD%CLNAME(1:12)
          IPT=IPT+2*NFLEVG
        ENDIF
      ENDIF
  !   Passive scalars :
      DO JVAR=1,NFPASS
        IF (IPT+NFLEVG > IFLDSPG) THEN
          CALL ABOR1('SUSPECA : INTERNAL ERROR IN SETUP OF FIELDS')
        ELSE
          CLSUFF(IPT+1:IPT+NFLEVG)=TFP_SCVA(JVAR)%CLNAME(1:12)
          IPT=IPT+NFLEVG
        ENDIF
      ENDDO
  !   Ozone :
      IF (LSPO3) THEN
        IF (IPT+NFLEVG > IFLDSPG) THEN
          CALL ABOR1('SUSPECA : INTERNAL ERROR IN SETUP OF FIELDS')
        ELSE
          CLSUFF(IPT+1:IPT+NFLEVG)=TFP_O3MX%CLNAME(1:12)
          IPT=IPT+NFLEVG
        ENDIF
      ENDIF
    ENDIF
  ENDIF

  IF (IPT.NE.IFLDSPG) THEN
    CALL ABOR1('SUSPECA : FIELDS DESCRIPTORS ARE UNCOMPLETE !')
  ENDIF 

!        2.2 Setup chunks of fields

! Within a chunk, all fields must belong to the same V-set
  IF (NPROC > 1) THEN
!   Spare communications
    ICHUNKS=NPRTRV
    ALLOCATE(IFLDSCH(NPRTRV))
    ALLOCATE(IVDIS(NPRTRV))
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
    ALLOCATE(IFLDSCH(ICHUNKS))
    IFLDSCH(:)=1
    ALLOCATE(IVDIS(ICHUNKS))
    IVDIS(:)=1
    ISEND=1
    IRECV=1
  ENDIF

!        2.3 Read and distribute data

  DO JACTION=ISEND,IRECV

    ICHOFF=0

    DO JCH=1, ICHUNKS

!*         2.3.1 Setup distribution among I/O processors

      CALL SUMPIOH(IFLDSCH(JCH),NPROC,NSTRIN,INFD,IFLDOFF)

      IF (JACTION == ISEND) THEN     

!*         2.3.2 I/O processors read and send fields to set-V processors

        IF (INFD(MYPROC) > 0) THEN
          ALLOCATE(ZSPBUF(NSPEC2G,INFD(MYPROC)))
          DO JFLD=1,INFD(MYPROC) 
            IFLDG=ICHOFF+IFLDOFF(MYPROC)+JFLD
            CALL FACILE(IREP,IUNTIN,CLPREF(IFLDG),ILEVG(IFLDG),CLSUFF(IFLDG),&
             &ZDATA,LLCOSP)
            CALL SPREORD(1,ZDATA,ZSPBUF(1,JFLD),LLFILE_TO_MODEL)
          ENDDO
          IF (ISEND /= IRECV) THEN
            CALL DISSPEC0(MYPROC,IVDIS(JCH),JCH,JACTION,NSPEC2G,INFD(MYPROC),&
             &NPOSSP,NPRTRW,ZSPBUF)
          ENDIF
          IF (IVDIS(JCH) /= MYSETV) THEN
            DEALLOCATE(ZSPBUF)
          ENDIF
        ENDIF

      ENDIF

!*         2.3.3 set-V processors (receive and) split the spectral buffer

      IF (IVDIS(JCH) == MYSETV) THEN

      DO JSETW=1, NPRTRW
        CALL SET2PE(IPROC,0,0,JSETW,MYSETV)
        IF (INFD(IPROC) > 0) THEN
          IF (JACTION == ISEND) THEN
            IF (JSETW == MYSETW) THEN
              ISPOFF=NPOSSP(MYSETW)-1
            ELSE 
              CYCLE
            ENDIF
          ELSEIF (JACTION == IRECV) THEN     
            IF (JSETW == MYSETW) THEN
              CYCLE
            ELSE
              ISPOFF=0
              ALLOCATE(ZSPBUF(NSPEC2,INFD(IPROC)))
              CALL DISSPEC0(IPROC,IVDIS(JCH),JCH,JACTION,NSPEC2,INFD(IPROC),&
               &NPOSSP,NPRTRW,ZSPBUF)
            ENDIF 
          ENDIF
          DO JFLD=1,INFD(IPROC)
            IFLDG=ICHOFF+IFLDOFF(IPROC)+JFLD
            IF     (CLSUFF(IFLDG) == CLFIS(5:)) THEN
!             Orography :
              DO JSP=1,NSPEC2
                PSPOR(JSP)=ZSPBUF(JSP+ISPOFF,JFLD)
              ENDDO
            ELSEIF (CLSUFF(IFLDG) == TFP_SP%CLNAME(5:)) THEN
!             Surface pressure :
              DO JSP=1,NSPEC2
                PSPSP(JSP)=ZSPBUF(JSP+ISPOFF,JFLD)
              ENDDO
            ELSEIF (CLSUFF(IFLDG) == CLU      ) THEN
!             Wind/x momentum
              DO JSP=1,NSPEC2
                ZSPU(ILEVL(IFLDG),JSP)=ZSPBUF(JSP+ISPOFF,JFLD)
              ENDDO
            ELSEIF (CLSUFF(IFLDG) == CLV      ) THEN
!             Wind/y momentum :
              DO JSP=1,NSPEC2
                ZSPV(ILEVL(IFLDG),JSP)=ZSPBUF(JSP+ISPOFF,JFLD)
              ENDDO
            ELSEIF (CLSUFF(IFLDG) == TFP_PSI%CLNAME(1:12)) THEN
!             Psi : 
              DO JSP=1,NSPEC2
                PSPDIV(ILEVL(IFLDG),JSP)=ZSPBUF(JSP+ISPOFF,JFLD)*&
                 &RLAPDI(NVALUE(JSP))
              ENDDO
            ELSEIF (CLSUFF(IFLDG) == TFP_KHI%CLNAME(1:12)) THEN
!             Khi :
              DO JSP=1,NSPEC2
                PSPVOR(ILEVL(IFLDG),JSP)=ZSPBUF(JSP+ISPOFF,JFLD)*&
                 &RLAPDI(NVALUE(JSP))
              ENDDO
            ELSEIF (CLSUFF(IFLDG) == TFP_T%CLNAME(1:12)) THEN
!             Temperature :
              DO JSP=1,NSPEC2
                PSPT(ILEVL(IFLDG),JSP)=ZSPBUF(JSP+ISPOFF,JFLD)
              ENDDO
            ELSEIF (CLSUFF(IFLDG) == TFP_Q%CLNAME(1:12)) THEN
!             Humidity :
              DO JSP=1,NSPEC2
                PSPQ(ILEVL(IFLDG),JSP)=ZSPBUF(JSP+ISPOFF,JFLD)
              ENDDO
            ELSEIF (CLSUFF(IFLDG) == TFP_W%CLNAME(1:12)) THEN
!             Liquid water :
              DO JSP=1,NSPEC2
                PSPW(ILEVL(IFLDG),JSP)=ZSPBUF(JSP+ISPOFF,JFLD)
              ENDDO
            ELSEIF (CLSUFF(IFLDG) == TFP_S%CLNAME(1:12)) THEN
!             Ice :
              DO JSP=1,NSPEC2
                PSPS(ILEVL(IFLDG),JSP)=ZSPBUF(JSP+ISPOFF,JFLD)
              ENDDO
            ELSEIF (CLSUFF(IFLDG) == TFP_PD%CLNAME(1:12)) THEN
!             NH Pressure departure :
              DO JSP=1,NSPEC2
                PSPSPD(ILEVL(IFLDG),JSP)=ZSPBUF(JSP+ISPOFF,JFLD)/&
                 &SITLAF(ILEVG(IFLDG))
              ENDDO
            ELSEIF (CLSUFF(IFLDG) == TFP_VD%CLNAME(1:12)) THEN
!             NH vertical divergence :
              DO JSP=1,NSPEC2
                PSPSVD(ILEVL(IFLDG),JSP)=ZSPBUF(JSP+ISPOFF,JFLD)/&
                 &SIDPHI(ILEVG(IFLDG))
              ENDDO
            ELSEIF (CLSUFF(IFLDG) == TFP_O3MX%CLNAME(1:12) .AND. LSPO3) THEN
!             Ozone :
              DO JSP=1,NSPEC2
                PSPO3(ILEVL(IFLDG),JSP)=ZSPBUF(JSP+ISPOFF,JFLD)
              ENDDO
            ELSE
!             Passive scalars :
              DO JVAR=1,NFPASS
                IF (CLSUFF(IFLDG) == TFP_SCVA(JVAR)%CLNAME(1:12)) THEN
                  DO JSP=1,NSPEC2
                    PSPSV(ILEVL(IFLDG),JSP,JVAR)=ZSPBUF(JSP+ISPOFF,JFLD)
                  ENDDO
                ENDIF
              ENDDO
            ENDIF
          ENDDO
          DEALLOCATE(ZSPBUF)
        ENDIF
      ENDDO

      ENDIF

      ICHOFF=ICHOFF+IFLDSCH(JCH)

    ENDDO ! JCH

  ENDDO ! JACTION

!       2.4 Release descriptors

  DEALLOCATE(CLPREF)
  DEALLOCATE(CLSUFF)
  DEALLOCATE(ILEVG )
  DEALLOCATE(ILEVL )
  DEALLOCATE(IVSET )
  DEALLOCATE(IFLDSCH)
  DEALLOCATE(IVDIS)

!       2.5 Change surface pressure variable to be consistant with NLOSP

! unless KFILE=3 (file contains increments)
  IF (KFILE /= 3) THEN
    IF (N3DINI == 0) THEN
      CALL SUSPSP(PSPSP)
    ENDIF
  ENDIF

!       2.6 Compute Vorticity, Divergence & mean wind from geographical wind

  IF (LELAM) THEN
    WRITE (NULOUT,*)' SUSPECA : U.GEO,V.GEO --> VOR,DIV + MEAN U,V '
    CALL EUVGEOVD(NFLSUR,NFLEVL,PSPVOR,PSPDIV,PSPUB,PSPVB,ZSPU,ZSPV)
    DEALLOCATE(ZSPU)
    DEALLOCATE(ZSPV)
  ENDIF

ENDIF ! (IFLDSPG > 0)


!       2.7 Close file and release descriptors

IF (LDATA .AND. MYPROC <= NSTRIN) THEN
  CALL FAIRME(IREP,IUNTIN,'UNKNOWN')
  DEALLOCATE(ZDATA)
ENDIF

!*       3. INITIALIZE WITH ARTIFICIAL DATA
!           -------------------------------

IF (N3DINI /= 0) THEN
  LLINOR=(.NOT.LDATA) .AND. LDINOR
  IF (LELAM .OR. LNHDYN .OR. LSPO3 .OR. (NFPASS > 0)) THEN
    CALL ABOR1('SUSPECA : MISSING CODE IN SUSPECG1')
  ENDIF
  CALL SUSPECG1(PSPVOR,PSPDIV,PSPT,PSPQ,PSPO3,PSPW,PSPS,PSPSP,PSPOR,&
   &LLINOR,LLSPOR)
ENDIF


RETURN

END SUBROUTINE SUSPECA
