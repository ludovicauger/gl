MODULE DIWRGRID_MOD

!     Purpose.
!     --------
!       To gather a set of global gridpoint fields from processors.

!     Author.
!     -------
!        R. El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 31-Mar-2010 from DIWGRID
!        P. Marguinaud : 01-Jan-2011; add DIWRGRID_RECVX to handle fields
!                        with a header 
!        0. Vignes : 08-Jun-2010 Added GATHERV option (from S. Saarinen)
!        P. Marguinaud : 05-Jul-2011 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : MYPROC   ,NSTA     ,NONL     ,&
 & NPTRFRSTLAT,NFRSTLAT ,NLSTLAT  ,NPRCIDS ,NGPSET2PE
USE YOMTAG   , ONLY : MTAGDISTGP
USE YOMGEM   , ONLY : NLOENG ,NGPTOT ,NGPTOTG ,NGPTOTL  
USE YOMCT0   , ONLY : N_REGIONS ,N_REGIONS_NS ,NPRINTLEV
USE MPL_MODULE, ONLY : MPL_SEND, MPL_RECV, MPL_GATHERV

PRIVATE
PUBLIC DIWRGRID_SEND, DIWRGRID_RECV, DIWRGRID_RECVX

CONTAINS
!=============================================================
SUBROUTINE DIWRGRID_SEND(KIOPROC,KNUM,PREAL,KCH,LD_GATHERV)

!     Purpose.
!     --------
!       To distribute a set of global gridpoint fields among processors.

!        Explicit arguments :
!        --------------------
!           - KIOPROC : I/O processor involved
!           - KNUM    : number of fields to send/receive
!           - PREAL   : local gridpoint fields
!           - KCH     : chunk number
!           - LD_GATHERV : whether to use MPL_GATHERV (optional)
!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KIOPROC 
INTEGER(KIND=JPIM),INTENT(IN) :: KNUM 
INTEGER(KIND=JPIM),INTENT(IN) :: KCH
REAL(KIND=JPRB),INTENT(IN)    :: PREAL(NGPTOT,KNUM)
LOGICAL,OPTIONAL,INTENT(IN)   :: LD_GATHERV

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: ILEN, ITAG
LOGICAL :: LL_GATHERV
REAL(KIND=JPRB), ALLOCATABLE :: ZBUF(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DIWRGRID_MOD:DIWRGRID_SEND',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

LL_GATHERV = .FALSE.
IF (PRESENT(LD_GATHERV)) LL_GATHERV = LD_GATHERV

!     send fields to output node  :  KIOPROC

ILEN=NGPTOT*KNUM
IF (ILEN > 0 .AND. NPRCIDS(KIOPROC) /= MYPROC) THEN
  IF (LL_GATHERV) THEN
    ! Should really make a version of MPL_GATHERV accepting 2D fields
    ALLOCATE(ZBUF(ILEN))
    ZBUF(:) = RESHAPE(PREAL,SHAPE(ZBUF))
    CALL MPL_GATHERV(ZBUF,NPRCIDS(KIOPROC),CDSTRING='DIWRGRID_MOD:DIWRGRID_SEND')
    IF (NPRINTLEV == 2) THEN
      WRITE(NULOUT,*) 'DIWRGRID_SEND : gatherv g.p. field to ',NPRCIDS(KIOPROC)
    ENDIF
    DEALLOCATE(ZBUF)
  ELSE
    ITAG=MTAGDISTGP+KCH
    CALL MPL_SEND(PREAL,KDEST=NPRCIDS(KIOPROC),KTAG=ITAG,CDSTRING='DIWRGRID_MOD:DIWRGRID_SEND')  
    IF (NPRINTLEV == 2) THEN
      WRITE(NULOUT,*) 'DIWRGRID_SEND :  send gridpoint field to ',NPRCIDS(KIOPROC),&
       & ' with tag ',ITAG, ' KNUM = ', KNUM, ' NGPTOT = ', NGPTOT
    ENDIF
  ENDIF
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DIWRGRID_MOD:DIWRGRID_SEND',1,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

END SUBROUTINE DIWRGRID_SEND
!=============================================================
SUBROUTINE DIWRGRID_RECV(KNUM,PREAL,KCH,PREALG,LD_GATHERV)

!     Purpose.
!     --------
!       To distribute a set of global gridpoint fields among processors.

!        Explicit arguments :
!        --------------------
!           - KNUM    : number of fields to send/receive
!           - PREAL   : local gridpoint fields
!           - KCH     : chunk number
!           - PREALG  : global gridpoint fields
!           - LD_GATHERV : whether to use MPL_GATHERV (optional)
!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KNUM 
REAL(KIND=JPRB),INTENT(IN)    :: PREAL(NGPTOT,KNUM)
INTEGER(KIND=JPIM),INTENT(IN) :: KCH
REAL(KIND=JPRB),INTENT(OUT)   :: PREALG(NGPTOTG,KNUM)
LOGICAL,OPTIONAL,INTENT(IN)   :: LD_GATHERV

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DIWRGRID_MOD:DIWRGRID_RECV',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

CALL DIWRGRID_RECVX(KNUM,PREAL,KCH,PREALG,0,LD_GATHERV)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DIWRGRID_MOD:DIWRGRID_RECV',1,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

END SUBROUTINE DIWRGRID_RECV
!=============================================================
SUBROUTINE DIWRGRID_RECVX(KNUM,PREAL,KCH,PREALG,KHDRS,LD_GATHERV)

!     Purpose.
!     --------
!       To distribute a set of global gridpoint fields among processors.

!        Explicit arguments :
!        --------------------
!           - KNUM    : number of fields to send/receive
!           - PREAL   : local gridpoint fields
!           - KCH     : chunk number
!           - PREALG  : global gridpoint fields
!           - KHDRS   : size of header if any (optional)
!           - LD_GATHERV : whether to use MPL_GATHERV (optional)
!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KNUM 
REAL(KIND=JPRB),INTENT(IN)    :: PREAL(NGPTOT,KNUM)
INTEGER(KIND=JPIM),INTENT(IN) :: KCH
INTEGER(KIND=JPIM),INTENT(IN) :: KHDRS
REAL(KIND=JPRB),INTENT(OUT)   :: PREALG(KHDRS+NGPTOTG,KNUM)
LOGICAL,OPTIONAL,INTENT(IN)   :: LD_GATHERV

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) ::  IGL1, IGL2, IGLOFF, ILAST, ILEN, ILENB, IOFF, IRCV
INTEGER(KIND=JPIM) ::  IBUFLEN, ISENDER, ITAG, ITAGR, IOFFZ, JA, JB, JGL, J
INTEGER(KIND=JPIM), ALLOCATABLE :: IRECVCOUNTS(:)
LOGICAL :: LL_GATHERV
REAL(KIND=JPRB), ALLOCATABLE :: ZFLD(:) ! communication buffer
REAL(KIND=JPRB), ALLOCATABLE :: ZBUF(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DIWRGRID_MOD:DIWRGRID_RECVX',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

LL_GATHERV = .FALSE.
IF (PRESENT(LD_GATHERV)) LL_GATHERV = LD_GATHERV

IF (LL_GATHERV) THEN
  ALLOCATE(IRECVCOUNTS(1:SUM(N_REGIONS(1:N_REGIONS_NS))))
  ALLOCATE(ZFLD(NGPTOTG*KNUM))
  ALLOCATE(ZBUF(NGPTOT*KNUM))
  ZBUF(:) = RESHAPE(PREAL,SHAPE(ZBUF))
  DO JA=1,N_REGIONS_NS
    DO JB=1,N_REGIONS(JA)
      IRCV=NGPSET2PE(JA,JB)
      IRECVCOUNTS(IRCV) = NGPTOTL(JA,JB)*KNUM
    ENDDO
  ENDDO
  CALL MPL_GATHERV(ZBUF,NPRCIDS(MYPROC),PRECVBUF=ZFLD,&
   &               KRECVCOUNTS=IRECVCOUNTS,CDSTRING='DIWRGRID_MOD:DIWRGRID_RECVX')
  IF (NPRINTLEV == 2) THEN
    WRITE(NULOUT,*) 'DIWRGRID_RECV : gatherv recv g.p. fields'
  ENDIF
ENDIF

DO JA=1,N_REGIONS_NS
  IGLOFF=NPTRFRSTLAT(JA)
  IGL1  = NFRSTLAT(JA)
  IGL2  = NLSTLAT(JA)
  IOFF=0
  IF (JA > 1) THEN
    IF (NLSTLAT(JA-1) == NFRSTLAT(JA)) THEN
      ILAST=NLSTLAT(JA-1)-1
    ELSE
      ILAST=NLSTLAT(JA-1)
    ENDIF
    DO J=NFRSTLAT(1),ILAST
      IOFF=IOFF+NLOENG(J)
    ENDDO
  ENDIF
  DO JB=1,N_REGIONS(JA)
    ILEN=0
    DO JGL=IGL1,IGL2
      ILEN=ILEN+NONL(IGLOFF+JGL-IGL1,JB)
    ENDDO
    IRCV=NGPSET2PE(JA,JB)
    ILENB=ILEN*KNUM
    IF (LL_GATHERV) THEN
      IOFFZ = SUM(IRECVCOUNTS(1:IRCV-1)) + 1
      IF (ILENB /= IRECVCOUNTS(IRCV)) THEN
        WRITE(NULOUT,*) 'IRCV = ',IRCV, ' ILENB = ',ILENB,&
         &              ' IBUFLEN = ',IRECVCOUNTS(IRCV)
        CALL ABOR1('DIWRGRID_RECV: INVALID GATHERV RECEIVE MESSAGE LENGTH')
      ENDIF
      CALL DIWRGRID_SETTLE(IGLOFF,IGL1,IGL2,JB,IOFF,KNUM,ILEN,&
       &                   ZFLD(IOFFZ),PREALG,KHDRS)
    ELSE
      ITAG=MTAGDISTGP+KCH
      ALLOCATE(ZFLD(ILENB))
      IF (ILENB > 0 .AND. NPRCIDS(IRCV) /= MYPROC) THEN
        CALL MPL_RECV(ZFLD,KSOURCE=NPRCIDS(IRCV),KTAG=ITAG, &
         & KOUNT=IBUFLEN,KFROM=ISENDER,KRECVTAG=ITAGR,CDSTRING='DIWRGRID_MOD:DIWRGRID_RECVX')  
        IF (ILENB /= IBUFLEN) THEN
          WRITE(NULOUT,*) 'KSOURCE = ', NPRCIDS(IRCV), 'KFROM = ', ISENDER
          WRITE(NULOUT,*) 'ILENB = ',ILENB,' IBUFLEN = ',IBUFLEN
          CALL ABOR1('DIWRGRID_RECV: INVALID RECEIVE MESSAGE LENGTH')
        ENDIF 
        IF (NPRINTLEV == 2) THEN
          WRITE(NULOUT,*) 'DIWRGRID_RECV : recv gridpoint field from ',ISENDER,&
         & ' with tag ',ITAGR, ' KNUM = ', KNUM
        ENDIF
      CALL DIWRGRID_SETTLE(IGLOFF,IGL1,IGL2,JB,IOFF,KNUM,ILEN,ZFLD,PREALG,KHDRS)
      ELSE
        IF (ILEN /= NGPTOT) THEN
          WRITE(NULOUT,*) 'ILEN = ',ILEN,' NGPTOT = ',NGPTOT
          CALL ABOR1('DIWRGRID_RECV: INVALID COMPUTED LOCAL LENGTH')
        ENDIF
      CALL DIWRGRID_SETTLE(IGLOFF,IGL1,IGL2,JB,IOFF,KNUM,NGPTOT,PREAL,PREALG,KHDRS)
      ENDIF
      DEALLOCATE(ZFLD)
    ENDIF
  ENDDO
ENDDO

IF (LL_GATHERV) THEN
  DEALLOCATE(IRECVCOUNTS)
  DEALLOCATE(ZFLD)
  DEALLOCATE(ZBUF)
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DIWRGRID_MOD:DIWRGRID_RECVX',1,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

END SUBROUTINE DIWRGRID_RECVX
!=============================================================
SUBROUTINE DIWRGRID_SETTLE(KGLOFF,KGL1,KGL2,KB,KOFF,KNUM,KGPTOT,PREAL,PREALG,KHDRS)

!     Purpose.
!     --------
!       To settle into order the gridpoint contribution from each proc.

!        Explicit arguments :
!        --------------------
!           - KNUM    : number of fields to send/receive
!           - PREAL   : local gridpoint fields
!           - PREALG  : global gridpoint fields
!           - KHDRS   : size of header
!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KGLOFF,KGL1,KGL2,KB,KOFF,KNUM,KGPTOT,KHDRS
REAL(KIND=JPRB),INTENT(IN)    :: PREAL(KGPTOT,KNUM)
REAL(KIND=JPRB),INTENT(OUT)   :: PREALG(KHDRS+NGPTOTG,KNUM)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) ::  JFLD, JGL, JLON, II, ILOFF
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DIWRGRID_MOD:DIWRGRID_SETTLE',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

DO JFLD=1,KNUM
  II=0
  ILOFF=0
  DO JGL=KGL1,KGL2
    DO JLON=1,NONL(KGLOFF+JGL-KGL1,KB)
      PREALG(KHDRS+KOFF+ILOFF+NSTA(KGLOFF+JGL-KGL1,KB)+JLON-1,JFLD)=PREAL(II+JLON,JFLD)  
    ENDDO
    II=II+NONL(KGLOFF+JGL-KGL1,KB)
    ILOFF=ILOFF + NLOENG(JGL)
  ENDDO
ENDDO

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DIWRGRID_MOD:DIWRGRID_SETTLE',1,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

END SUBROUTINE DIWRGRID_SETTLE
!=============================================================
END MODULE DIWRGRID_MOD
