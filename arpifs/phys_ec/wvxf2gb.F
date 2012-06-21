      SUBROUTINE WVXF2GB(KUG,KVG,KLENG)


      USE PTRGP0   , ONLY : MWAVES0
      USE YOMIOS   , ONLY : NIOGPP   ,NPCKFGP  ,NEXPBGP
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDLON    ,NPROMA
      USE YOMDPHY  , ONLY : NGP
      USE YOMCT0   , ONLY : NPROC    ,LIOGPP   ,LMESSP   ,NSTEPINI ,
     &                      CTYPE    ,LOBSC1
      USE YOMLUN   , ONLY : NULOUT
      USE YOMGEM   , ONLY : NLOEN    ,NGPTOT   ,NGPTOTG  ,NGPTOTMX
      USE YOMGRB   , ONLY : NSEC0    ,NSEC1    ,NSEC3    ,NSEC4    ,
     &            RSEC3    ,NSEC2GG  ,RSEC2
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,
     &            NSLBR
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDYN   , ONLY : TSTEP
      USE YOMMPI   , ONLY : MREALT

#ifdef DOC

!**** *WVXF2GB*  - Initialize the wave gridpoint fields from GRIB

!     Purpose.
!     --------
!           Initialize the gridpoint fields of the model from GRIB file.

!**   Interface.
!     ----------
!        *CALL* *SUGRIDG(....*

!        Explicit arguments : 
!        ------------------
!               KFILE   - indicator for which file is to be read
!                         KFILE = 0 the CFNISH file is read
!                         KFILE = 1 the CFNGSH file is read
!                         KFILE = 2 the CFNRF  file is read
!                         KFILE = 5 the CFNPL file is read
!               KGP     - dimension for PFIELD
!               LDINOR  - switch for initializing the orography
!               LDSPOR  - switch indicating whether spectral orography
!                         field has been read
!        Implicit arguments :
!        --------------------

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
!        LARS ISAKSEN *ECMWF*
!        JIM DOYLE
!        Modified 97-06-13 by J. Bidlot : make use of the wave specific
!                                         part of the work array.

!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


      REAL ZBUFU(NDLON*(NDGL+2))
      REAL ZBUFV(NDLON*(NDGL+2))
      REAL ZFLOCU(NGPTOTMX)
      REAL ZFLOCV(NGPTOTMX)
      REAL ZHELP1(NGPTOTMX), ZHELP2(NGPTOTMX)
      REAL ZGP(NPROMA,NGP)
      INTEGER KUG(NDLON*NDGL),KVG(NDLON*NDGL)
      INTEGER ISEC1(100)

      INTERFACE
#include "sc2rdg.h"
      END INTERFACE

! SET NEW HEADER RECORD PARAMETERS
      DO I=1,100
        ISEC1(I)=NSEC1(I)
      ENDDO

      KLENG = NGPTOTG

      IUFLD = MWAVES0+1

      IVFLD = MWAVES0+2 

      IF(LMESSP )THEN
!*       READ WORK FILE
        DO JSTGLO=1,NGPTOT,NPROMA
          IST    = 1
          IEND   = MIN(NPROMA,NGPTOT-JSTGLO+1)
          IPCT   = 1

          CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &      GPPBUF,NLENGPPB,NSTAGPPB(IPCT),JSTGLO,LIOGPP,
     &      IST,IEND,NPCKFGP,NEXPBGP,ZGP)

!*       COPY DATA INTO WORKFILE
          DO JGL =IST,IEND
            ZFLOCU(JSTGLO+JGL-1) = ZGP(JGL,IUFLD)
            ZFLOCV(JSTGLO+JGL-1) = ZGP(JGL,IVFLD)
          ENDDO

        ENDDO

!       WRITE(0,*) ' WVXF2GB  : Before OSNDGPF. myproc = ',myproc
!       WRITE(nulout,*) ' WVXF2GB  : Before OSNDGPF. myproc = ',myproc
        CALL OSNDGPF(ZFLOCU,0,IUFLD,1)
        CALL OSNDGPF(ZFLOCV,0,IVFLD,1)
!       WRITE(0,*) ' WVXF2GB  : Before ORCVGPF. myproc = ',myproc
!       WRITE(nulout,*) ' WVXF2GB  : Before ORCVGPF. myproc = ',myproc
        IF(MYPROC.EQ.1) THEN
          IF(NPROC.EQ.1) THEN
            ZBUFU(1:NGPTOT)=ZFLOCU(1:NGPTOT)
            ZBUFV(1:NGPTOT)=ZFLOCV(1:NGPTOT)
          ELSE
            CALL ORCVGPF(ZBUFU,ZHELP1,0,IUFLD)
            CALL ORCVGPF(ZBUFV,ZHELP2,0,IVFLD)
          ENDIF
        ENDIF

!       WRITE(0,*) ' WVXF2GB  : Before 1st BARRIER. myproc = ',myproc
!       WRITE(nulout,*) ' WVXF2GB  : Before 1st BARRIER. myproc = ',
!    &        myproc
        CALL MPE_BARRIER(IERR)
        IF (IERR.LT.0) CALL ABOR1('wvxf2bg : MPE_BARRIER error')

        ITAG=9998
!       WRITE(0,*) ' WVXF2GB  : Before 1st send/recv. myproc = ',myproc
!       WRITE(nulout,*) ' WVXF2GB  : Before 1st send/recv. myproc = ',
!    &        myproc
        IF(MYPROC.EQ.1) THEN
          DO JROC=2,NPROC
            CALL MPE_SEND(ZBUFU,NGPTOTG,MREALT,NPRCIDS(JROC),ITAG,
     &          0,0,0,IERR) 
            IF (IERR.LT.0)  CALL ABOR1(' WV?><!@# : ERROR IN MPE_SEND')
          ENDDO
        ELSE 
          CALL MPE_RECV(ZBUFU,NGPTOTG,MREALT,NPRCIDS(1),ITAG,
     &         0,0,0,ILRECV,IRECVID,ITAGR,IERR)
          IF (IERR.LT.0)  CALL ABOR1(' WV?><!@# : ERROR IN MPE_RECV')
        ENDIF

!       WRITE(0,*) ' WVXF2GB  : Before 2nd BARRIER. myproc = ',myproc
!       WRITE(nulout,*) ' WVXF2GB  : Before 2nd BARRIER. myproc = ',
!    &     myproc
        CALL MPE_BARRIER(IERR)
        IF (IERR.LT.0) CALL ABOR1('wvxf2bg : MPE_BARRIER error')

!       WRITE(0,*) ' WVXF2GB  : Before 2nd send/recv. myproc = ',myproc
!       WRITE(nulout,*) ' WVXF2GB  : Before 2nd send/recv. myproc = ',
!    &     myproc
        ITAG=9999
        IF(MYPROC.EQ.1) THEN
          DO JROC=2,NPROC
            CALL MPE_SEND(ZBUFV,NGPTOTG,MREALT,NPRCIDS(JROC),ITAG,
     &          0,0,0,IERR) 
            IF (IERR.LT.0)  CALL ABOR1(' WV?><!@# : ERROR IN MPE_SEND')
          ENDDO
        ELSE 
          CALL MPE_RECV(ZBUFV,NGPTOTG,MREALT,NPRCIDS(1),ITAG,
     &         0,0,0,ILRECV,IRECVID,ITAGR,IERR)
          IF (IERR.LT.0)  CALL ABOR1(' WV?><!@# : ERROR IN MPE_RECV')
        ENDIF

!       WRITE(0,*) ' WVXF2GB  : Before 3rd BARRIER. myproc = ',myproc
!       WRITE(nulout,*) ' WVXF2GB  : Before 3rd BARRIER. myproc = ',
!    &     myproc
        CALL MPE_BARRIER(IERR)
        IF (IERR.LT.0) CALL ABOR1('wvxf2bg : MPE_BARRIER error')

      ELSE

!*       READ WORK FILE
        IROFGR=0
        DO JJPCT=NDGSA,NSLBR
          IF (NSLBCT(3,JJPCT) .EQ. 1) THEN
            ISTROW  = MAX(1,NSLBCT(1,JJPCT))
            IENDROW = MIN(NDGL,NSLBCT(2,JJPCT))

            IST    = NCIST(ISTROW)
            IEND   = NCIEND(IENDROW)
            IPCT   = JJPCT

            CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &        GPPBUF,NLENGPPB,NSTAGPPB(IPCT),1,LIOGPP,
     &        IST,IEND,NPCKFGP,NEXPBGP,ZGP)

!*       COPY DATA INTO WORKFILE
            DO JGL =ISTROW,IENDROW
              IROF = NSTABUF(JGL)
              DO JLON=1,NLOEN(JGL)
                IROFGR = IROFGR+1
                ZBUFU(IROFGR) = ZGP(IROF+JLON,IUFLD)
                ZBUFV(IROFGR) = ZGP(IROF+JLON,IVFLD)
              ENDDO
            ENDDO

          ENDIF
        ENDDO
!       WRITE(NULOUT,'(A,I6)') 
!    1       ' WVRG2GB IROFGR= ',IROFGR
      ENDIF

      ZMINU=ZBUFU(1)
      ZMINV=ZBUFV(1)
      ZMAXU=ZBUFU(1)
      ZMAXV=ZBUFV(1)
      ZMEANU=ZBUFU(1)
      ZMEANV=ZBUFV(1)
      DO JJ=2,KLENG
        ZMINU=MIN(ZMINU,ZBUFU(JJ))
        ZMINV=MIN(ZMINV,ZBUFV(JJ))
        ZMAXU=MAX(ZMAXU,ZBUFU(JJ))
        ZMAXV=MAX(ZMAXV,ZBUFV(JJ))
        ZMEANU=ZMEANU+ZBUFU(JJ)
        ZMEANV=ZMEANV+ZBUFV(JJ)
      ENDDO
      ZMEANU=ZMEANU/KLENG
      ZMEANV=ZMEANV/KLENG
!       WRITE(0,*) ' WVXF2GB  : ZMINU,ZMAXU,ZMEANU ',
!    &    ZMINU,ZMAXU,ZMEANU,' myproc=',myproc
!       WRITE(0,*) ' WVXF2GB  : ZMINV,ZMAXV,ZMEANV ',
!    &    ZMINV,ZMAXV,ZMEANV,' myproc=',myproc
!       WRITE(NULOUT,*) ' WVXF2GB  : ZMINU,ZMAXU,ZMEANU ',
!    &    ZMINU,ZMAXU,ZMEANU
!       WRITE(NULOUT,*) ' WVXF2GB  : ZMINV,ZMAXV,ZMEANV ',
!    &    ZMINV,ZMAXV,ZMEANV


!*       WRITE SURFACE FIELDS

!  GIVE THE CODE OF THE 10 m WIND
      IGRIBCD=165

      CALL MODNSEC(IGRIBCD,0,'GG','SFC',ZDUMMY)
! SET NEW HEADER RECORD PARAMETERS
      DO I=1,100
        ISEC1(I)=NSEC1(I)
      ENDDO

      ISEC1(6)=165

      ! Set forecast range in minutes. Add the initial range nstepini (hours)
      ! of 4DVar trajectory run in case it starts from type=fc.
      ISEC1(15)=0
      JCONS=60
      IF ((CTYPE.EQ.'fc').AND.LOBSC1) THEN
        ISEC1(16)=NINT((REAL(NSTEP)*TSTEP+NSTEPINI*3600)/REAL(JCONS))
      ELSE
        ISEC1(16)=NINT(REAL(NSTEP)*TSTEP/REAL(JCONS))
      ENDIF
      IF(ISEC1(16).GE.(2**16-1)) THEN
        ISEC1(15)=1
        JCONS=3600
        ISEC1(16)=NINT(REAL(NSTEP)*TSTEP/REAL(JCONS))
      ENDIF
      ISEC1(18)=10
      CALL GRIBEX(NSEC0,ISEC1,NSEC2GG,RSEC2,NSEC3,RSEC3,NSEC4,
     &            ZBUFU,KLENG,KUG,KLENG,IWORD,'C',IERR)

      IF (IERR.GT.0) THEN
        WRITE(NULOUT,'(A,I3)')
     &      ' RETURN CODE FOR GRIBEX ',IERR
        CALL ABOR1(' PB IN WVRG2GB (GRIBEX) ')
      ENDIF
!  GIVE THE CODE OF THE 10 m WIND
      IGRIBCD=166 

      CALL MODNSEC(IGRIBCD,0,'GG','SFC',ZDUMMY)
! SET NEW HEADER RECORD PARAMETERS
      DO I=1,100
        ISEC1(I)=NSEC1(I)
      ENDDO

      ISEC1(6)=166

      ISEC1(15)=0
      JCONS=60
      ISEC1(16)=NINT(REAL(NSTEP)*TSTEP/REAL(JCONS))
      IF(ISEC1(16).GE.(2**16-1)) THEN
        ISEC1(15)=1
        JCONS=3600
        ISEC1(16)=NINT(REAL(NSTEP)*TSTEP/REAL(JCONS))
      ENDIF
      ISEC1(18)=10
      CALL GRIBEX(NSEC0,ISEC1,NSEC2GG,RSEC2,NSEC3,RSEC3,NSEC4,
     &            ZBUFV,KLENG,KVG,KLENG,IWORD,'C',IERR)

      IF (IERR.GT.0) THEN
        WRITE(NULOUT,'(A,I3)')
     &      ' RETURN CODE FOR GRIBEX ',IERR
        CALL ABOR1(' PB IN WVRG2GB (GRIBEX) ')
      ENDIF

!       WRITE(0,*) ' WVXF2GB  : ZMINU,ZMAXU,ZMEANU A',
!    &    ZMINU,ZMAXU,ZMEANU,' myproc=',myproc
!       WRITE(0,*) ' WVXF2GB  : ZMINV,ZMAXV,ZMEANV A',
!    &    ZMINV,ZMAXV,ZMEANV,' myproc=',myproc
!       WRITE(NULOUT,*) ' WVXF2GB  : ZMINU,ZMAXU,ZMEANU A',
!    &    ZMINU,ZMAXU,ZMEANU
!       WRITE(NULOUT,*) ' WVXF2GB  : ZMINV,ZMAXV,ZMEANV A',
!    &    ZMINV,ZMAXV,ZMEANV


!     IF (NPROC.GT.1) THEN
!        IF(LOUTPUT) THEN
!          CLOSE(NULOUT)
!        ENDIF
!        CALL MPE_BARRIER(IERR)
!     ENDIF
!     CALL ABOR1(' IN WVRG2GB ')

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE WVXF2GB
