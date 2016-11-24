MODULE ERAS_RSBIASCORR
  USE PARKIND1 , ONLY : JPIM, JPRB
  USE yomlun   , ONLY : NULOUT, RESERVE_LUN, FREE_LUN
  USE yomancs  , ONLY : RMDI
  USE YOMMP0   , ONLY : MYPROC
  USE MPL_MODULE,ONLY : MPL_BROADCAST

!-----------------------------------------------------------------------
!   ERAS_RSBIASCORR Module for RISE radiosonde bias correction

!   Purpose.
!   --------
!   Add  RISE radiosonde bias correction to the rs temp bias

!   Author.
!   -------
!   Hans Hersbach (ECMWF)

!   Modifications.
!   --------------
!   Original    2015/12/11
!------------------------------------------------------------------------

  IMPLICIT NONE
  PRIVATE
  PUBLIC READ_ERAS_RSBIASCORR, ADD_ERAS_RSBIAS ,CLEAN_ERAS_RSBIASCORR,LERAS_RSBIAS


  INTEGER(KIND=JPIM),  PARAMETER :: NSTAT=100000, NDAY=2, NPRES=1200
  INTEGER(KIND=JPIM)             :: ISINDX(NSTAT),IHINDX(0:23),NLEV,NSTA,NHOUR,NSRC
  REAL(KIND=JPRB)   ,ALLOCATABLE :: RPRES(:),RLAT(:),RLON(:),RSBIAS(:,:,:)
  REAL(KIND=JPRB)                :: RUNDEF,XPRES(NPRES)
  LOGICAL                        :: LERAS_RSBIAS=.FALSE.
  CHARACTER*200                  :: source
  CHARACTER(LEN=*),   PARAMETER  :: modname    = 'ERAS_RSBIASCORR: '

CONTAINS

!------------------------------------------------------------------------
SUBROUTINE READ_ERAS_RSBIASCORR(CBIASFILE)
  CHARACTER(LEN=*)  , INTENT(in) :: cbiasfile

  REAL(KIND=JPRB)                :: PRES,P1,P2,X,X1,X2
  INTEGER(KIND=JPIM)             :: IU,ISTA,IH,ILEV,J,J1,J2
  INTEGER(KIND=JPIM),ALLOCATABLE :: ISTATID(:),IHOUR(:)
  
  LERAS_RSBIAS=.TRUE.

  IF (MYPROC==1) THEN
     IU=RESERVE_LUN()
     write(nulout,*)modname//'Open ERAS RSBIASCORR file: ',trim(cbiasfile)

     open(iu,file=trim(cbiasfile),form="unformatted",action="read",err=1000)
     read(iu) nlev,nsta,nhour,nsrc
     write(nulout,*)modname//' nlev,nsta,nhour,nsrc: ',nlev,nsta,nhour,nsrc

     allocate(rpres(nlev),rlat(nlev),rlon(nlev),rsbias(nsta,nlev,nhour))
     allocate(ihour(nhour),istatid(nsta))
     read(iu) rundef,rpres,ihour,istatid,rlat,rlon
     write(nulout,*)modname//' rundef: ',rundef
     read(iu) rsbias
     read(iu) source(:nsrc)
     write(nulout,*)modname//'Source information: ',source(:nsrc)

     write(nulout,*)modname//'Number of pressures: ',nlev
     write(nulout,'(20F8.0)')rpres

     write(nulout,*)modname//'Number of stations: ',nsta
     write(nulout,'(20I6)')istatid

     write(nulout,*)modname//'Number of hours: ',nhour
     write(nulout,'(A,20I3)')modname,ihour
  ENDIF

  call mpl_broadcast(nlev  ,1,cdstring='READ_ERAS_RSBIASCORR   nlev:')
  call mpl_broadcast(nsta  ,1,cdstring='READ_ERAS_RSBIASCORR   nsta:')
  call mpl_broadcast(nhour ,1,cdstring='READ_ERAS_RSBIASCORR  nhour:')
  call mpl_broadcast(rundef,1,cdstring='READ_ERAS_RSBIASCORR rundef:')
  call mpl_broadcast(nsrc  ,1,cdstring='READ_ERAS_RSBIASCORR   nsrc:')

  IF (MYPROC/=1) THEN
     allocate(rpres(nlev),rlat(nlev),rlon(nlev),rsbias(nsta,nlev,nhour))
     allocate(ihour(nhour),istatid(nsta))
  ENDIF
  call mpl_broadcast(rpres  ,1,cdstring='READ_ERAS_RSBIASCORR   rpres:')
  call mpl_broadcast(rlat   ,1,cdstring='READ_ERAS_RSBIASCORR    rlat:')
  call mpl_broadcast(rlon   ,1,cdstring='READ_ERAS_RSBIASCORR    rlon:')
  call mpl_broadcast(rsbias ,1,cdstring='READ_ERAS_RSBIASCORR  rsbias:')
  call mpl_broadcast(ihour  ,1,cdstring='READ_ERAS_RSBIASCORR   ihour:')
  call mpl_broadcast(istatid,1,cdstring='READ_ERAS_RSBIASCORR istatid:')
  call mpl_broadcast(source ,1,cdstring='READ_ERAS_RSBIASCORR  source:')

!-Create station index
  isindx(:)=0
  do ista=1,nsta
     isindx(istatid(ista))=ista
  enddo
  deallocate(istatid)

!-Create hour index
  ihindx(:)=-1
  do ih=1,nhour
     ihindx(ihour(ih))=ih
  enddo
  deallocate(ihour)

!-Pre-compute vertical interpolation weights
  xpres(1:int(rpres(1)/100))=1.0 
  do ilev=1,nlev-1
     p1=rpres(ilev) ; p2=rpres(ilev+1)
     x1=log(p1    ) ; x2=log(p2    )
     j1=int(p1/100) ; j2=int(p2/100)
     j1=max(j1,1)   ; j2=min(j2,npres)
     do j=j1,j2-1
       x=log(100.*j)
       xpres(j)=ilev+(x-x1)/(x2-x1)
     enddo
  enddo
  xpres(int(rpres(nlev)/100):npres)=nlev 

  return
1000 continue
  call abor1(modname//" cannot open bias file")

END SUBROUTINE READ_ERAS_RSBIASCORR

!------------------------------------------------------------------------
SUBROUTINE ADD_ERAS_RSBIAS(KLEN,CSTATID,RPRES,KHOUR,PBIAS)

  INTEGER(KIND=JPIM), INTENT(   IN) :: KLEN
  CHARACTER(LEN=8)  , INTENT(   IN) :: CSTATID(KLEN)
  INTEGER(KIND=JPIM), INTENT(   IN) :: KHOUR(KLEN)
  REAL(KIND=JPRB),    INTENT(   IN) :: RPRES(KLEN)
  REAL(KIND=JPRB),    INTENT(INOUT) :: PBIAS(KLEN)

  INTEGER(KIND=JPIM) :: ISTAT, ISTATID, IHOUR, IPRES, J1, J2, ILEN, IERR
  REAL(KIND=JPRB)    :: RBCORR, X1,X2, C1, C2

  do ilen=1,klen
     if (PBIAS(ILEN)==RMDI) cycle

   !-Find station
     read(cstatid(ilen),*,iostat=ierr)istatid
     if (ierr/=0)         cycle   ! not numeric
     if (istatid > nstat) cycle   ! should not happen
     if (istatid <     1) cycle   ! should not happen
     istat=isindx(istatid)
     if (istat==0) cycle          ! no data available

   !-Find hour
     if( khour(ilen) > 23) cycle
     if( khour(ilen) <  0) cycle
     ihour=ihindx(khour(ilen))
     if (ihour==-1) cycle ! should not happen

   !-Vertical interpolation
     if (RPRES   (ILEN) == RMDI) cycle
     ipres=int(rpres(ilen)/100.)
     ipres=max(1,min(ipres,npres))
     j1=int(xpres(ipres)) ; j2=min(nlev,j1+1)
     x2=xpres(ipres)-j1   ; x1=1.0-x2

   !-If one of two is missing, take the correction of the other one
   !-If both levels are missing, apply zero correction
     c1=rsbias(istat,j1,ihour)
     c2=rsbias(istat,j2,ihour)
     if(c1==rundef) c1=c2
     if(c2==rundef) c2=c1
     if(c1==rundef) c1=0.0
     if(c2==rundef) c2=0.0

     RBCORR=x1*c1+x2*c2
     PBIAS(ILEN)=PBIAS(ILEN) + RBCORR   ! Please mind the PLUS sign !!!!
  enddo

END SUBROUTINE ADD_ERAS_RSBIAS

!------------------------------------------------------------------------
SUBROUTINE CLEAN_ERAS_RSBIASCORR
  deallocate(rpres,rlat,rlon,rsbias)
END SUBROUTINE CLEAN_ERAS_RSBIASCORR

!------------------------------------------------------------------------
END MODULE ERAS_RSBIASCORR
