      SUBROUTINE GPNORM1(PFLD,KDIM,KFIELDS,KSTGLO,KTYPE)

!**** *gpnorm1 * - Routine to calculate reproducible grid point norm

!     Purpose.
!     --------
! Routine to calculate reproducible grid point norm.

!**   Interface.
!     ----------
!        *CALL* *GPNORM1(PFLD,KDIM,KFIELDS,KSTGLO,KTYPE) *

!        Explicit arguments :
!        --------------------
!        PFLD     : if nproc is > 1 then PFLD is the distributed field
!        KDIM     : work dimension
!        KFIELDS  : number of levels
!        KSTGLO   : Offset identifying where actual work package starts
!        KTYPE    : =1 If field only contains points from real Globe
!                   =2 If field contains extension point and latitudes

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        MPE_SEND, MPE_RECV, MPE_BARRIER  -  Communication interface

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        L. Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original : 96-07-07
!     ------------------------------------------------------------------

      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,NSTA     ,NONL     ,
     &            NPTRFRSTLAT,NFRSTLAT ,NLSTLAT  ,NCOMBFLEN
      USE YOMTAG   , ONLY : MTAGGPNORM
      USE YOMMPI   , ONLY : MREALT
      USE YOMCT0   , ONLY : NPROC    ,NPRGPNS  ,NPRGPEW  ,NPRINTLEV,
     &            LALLOPR
      USE YOMDIM   , ONLY : NDGL
      USE YOMLUN   , ONLY : NULOUT
      USE YOMGEM   , ONLY : NLOENG   ,NSTAGP   ,NGPTOT   ,NGPTOTG  ,
     &            NGPTOTMX
      USE YOMGPN   , ONLY : GPNAUX

      IMPLICIT LOGICAL (L)

      INTEGER,INTENT(IN) :: KDIM,KFIELDS,KSTGLO,KTYPE
      REAL,INTENT(IN)    :: PFLD (KDIM,KFIELDS)

      REAL,ALLOCATABLE :: ZSTOBUF(:,:)
      REAL,ALLOCATABLE :: ZCOMBUF(:,:), ZSTOLOCAL(:,:)

      LLP = NPRINTLEV.GE.1 .OR. LALLOPR

      IGPNMASTER=1

!    Messages are chopped so total mailbox usage is kept below NCOMBFLEN

      ICOMBFLENP=NCOMBFLEN/NPROC
      IF (ICOMBFLENP.LT.KFIELDS) THEN
        CALL ABOR1('GPNORM1: NCOMBFLEN TOO SMALL, INCREASE IT')
      ENDIF

      INMAX=KSTGLO+KDIM-1

!     This call to gpnorm1 may only process KDIM=NPROMA subset of
!     the NGPTOT total number of grid points on this PE, so the
!     data has to be stored in a non-local array : GPNAUX.

      IF (.NOT.ALLOCATED(GPNAUX)) THEN
        ALLOCATE (GPNAUX(NGPTOTG,KFIELDS))
        IF(LLP)WRITE(NULOUT,9) 'GPNAUX   ',SIZE(GPNAUX),SHAPE(GPNAUX)
      ENDIF
      IF (NPROC.EQ.1) THEN
        IF (KTYPE.EQ.2) THEN
          IOFF=0
          DO JGL=1,NDGL
            IPTF=NSTAGP(JGL)+1
            DO JF=1,KFIELDS
              DO JL=1,NLOENG(JGL)
                GPNAUX(IOFF+JL,JF)=PFLD(IPTF+JL,JF)
              ENDDO
            ENDDO
            IOFF=IOFF+NLOENG(JGL)
          ENDDO
        ELSE
          DO JF=1,KFIELDS
            DO JL=KSTGLO,MIN(INMAX,NGPTOT)
              GPNAUX(JL,JF)=PFLD(JL-KSTGLO+1,JF)
            ENDDO
          ENDDO
        ENDIF
      ELSE
        IF(.NOT.ALLOCATED(ZSTOBUF)) ALLOCATE (ZSTOBUF(NGPTOTMX,KFIELDS))
        DO JF=1,KFIELDS
          DO JL=KSTGLO,MIN(INMAX,NGPTOT)
            ZSTOBUF(JL,JF)=PFLD(JL-KSTGLO+1,JF)
          ENDDO
        ENDDO
      ENDIF

      IF (INMAX.LT.NGPTOT) RETURN

!     Send data to IGPNMASTER

      IF (NPROC.GT.1) THEN
        IF (MYPROC.EQ.IGPNMASTER) THEN
          IF (.NOT.ALLOCATED(ZSTOLOCAL))
     &          ALLOCATE (ZSTOLOCAL(NGPTOTMX,KFIELDS))
          ZSTOLOCAL(:,:)=ZSTOBUF(:,:)
        ENDIF
        IGPPC=(ICOMBFLENP-1)/KFIELDS+1
        INUMCOM=(NGPTOTMX-1)/IGPPC+1
        IBUFLEN=IGPPC*KFIELDS
        ALLOCATE (ZCOMBUF(IGPPC,KFIELDS))

!       To limit mailbox usage and local memory usage the data is
!       chopped into INUMCOM packages.

        DO JCOM=1,INUMCOM
C                reduce magnitude of tags for portability to mpps
          IRANGE=1000
          ITAG = MOD(MTAGGPNORM+MYPROC*200+JCOM,IRANGE)
          IST=(JCOM-1)*IGPPC+1
          IEND=MIN(IST+IGPPC-1,NGPTOTMX)
          IF (MYPROC.NE.IGPNMASTER) THEN
            ZCOMBUF(1:IEND-IST+1,:)=ZSTOBUF(IST:IEND,:)
            CALL MPE_SEND(ZCOMBUF,IBUFLEN,MREALT,NPRCIDS(IGPNMASTER),
     &                    ITAG,0,0,0,IERR)
            IF( IERR.LT.0 )THEN
              CALL ABOR1(' GPNORM1: ERROR IN MPE_SEND')
            ENDIF
          ENDIF

          IF (MYPROC.EQ.IGPNMASTER) THEN
            DO JB=1,NPRGPEW
              DO JA=1,NPRGPNS

                IRCV = (JB-1)*NPRGPNS + JA
                IF (IRCV.EQ.IGPNMASTER) THEN
                  ZSTOBUF(IST:IEND,:)=ZSTOLOCAL(IST:IEND,:)
                ELSE
                  ITAG = MOD(MTAGGPNORM+IRCV*200+JCOM,IRANGE)
                  CALL MPE_RECV(ZCOMBUF,IBUFLEN,MREALT,NPRCIDS(IRCV),
     &                          ITAG,0,0,0,ILENR,ISENDER,ITAGR,IERR)
                  IF( IERR.LT.0 )THEN
                    CALL ABOR1(' GPNORM: ERROR IN MPE_RECV')
                  ENDIF
                  ZSTOBUF(IST:IEND,:)=ZCOMBUF(1:IEND-IST+1,:)
                ENDIF

!             Take split latitudes into account

                IOFF = 0
                IF(JA.GT.1) THEN
                  IF( NLSTLAT(JA-1).EQ.NFRSTLAT(JA) )THEN
                    ILAST = NLSTLAT(JA-1)-1
                  ELSE
                    ILAST = NLSTLAT(JA-1)
                  ENDIF
                  DO J=1,ILAST
                    IOFF = IOFF+NLOENG(J)
                  ENDDO
                ENDIF

!             Store the received data in the proper lat-long position

                IGLOFF = NPTRFRSTLAT(JA)
                IGL1 = MAX(1,NFRSTLAT(JA))
                IGL2 = MIN(NDGL,NLSTLAT(JA))
                ILEN = 0
                ILOFF = 0
                DO JGL=IGL1,IGL2
                  IGLG=IGLOFF+JGL-IGL1
                  ISTLOOP=MAX(1,IST-ILEN)
                  IENLOOP=MIN(NONL(IGLG,JB),IEND-ILEN)
                  DO JF=1,KFIELDS
!OCL NOALIAS
                    DO JLON=ISTLOOP,IENLOOP
                      GPNAUX(IOFF+ILOFF+NSTA(IGLG,JB)+JLON-1,JF)=
     &                 ZSTOBUF(ILEN+JLON,JF)
                    ENDDO
                  ENDDO
                  ILEN = ILEN + NONL(IGLG,JB)
                  ILOFF = ILOFF + NLOENG(JGL)
                ENDDO
              ENDDO
            ENDDO
          ENDIF
          CALL MPE_BARRIER(IERR)
          IF( IERR.LT.0 )THEN
            CALL ABOR1(' GPNORM1: ERROR IN MPE_BARRIER')
          ENDIF
        ENDDO
        DEALLOCATE (ZCOMBUF)
        DEALLOCATE (ZSTOBUF)
        IF (MYPROC.EQ.IGPNMASTER) DEALLOCATE (ZSTOLOCAL)
      ENDIF

! Now GPNAUX contains the core region for the whole Globe organised
! from N-S and E-W

      IF (MYPROC.EQ.IGPNMASTER.OR.NPROC.EQ.1) THEN
        WRITE(NULOUT,'(A)') '    GPNORM OUTPUT'
        WRITE(NULOUT,'(4(1X,A))') 'FIELD','    AVERAGE         ',
     &   '     MIMIMUM        ','     MAXIMUM        '
        DO JFLD=1,KFIELDS
          ZAVE=GPNAUX(1,JFLD)
          ZMIN=GPNAUX(1,JFLD)
          ZMAX=GPNAUX(1,JFLD)
          DO J=2,NGPTOTG
            ZAVE=ZAVE+GPNAUX(J,JFLD)
            ZMIN=MIN(ZMIN,GPNAUX(J,JFLD))
            ZMAX=MAX(ZMAX,GPNAUX(J,JFLD))
          ENDDO
          ZAVE=ZAVE/NGPTOTG
          WRITE(NULOUT,'(1X,I5,3(1X,E21.15))') JFLD,ZAVE,ZMIN,ZMAX
        ENDDO
      ENDIF

!     All data has been received and norms calculated, so GPNAUX 
!     can be deallocated

      DEALLOCATE (GPNAUX)
      IF (LLP) WRITE(NULOUT,99) 'GPNAUX    '

 9    FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
99    FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')

      RETURN
      END SUBROUTINE GPNORM1
