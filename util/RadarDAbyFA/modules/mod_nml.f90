      MODULE mod_nml

      use glkind,    only : jpim,jprb

      implicit none

      integer(kind=jpim), parameter :: mxnradars=14, mxnscans=3
      integer(kind=jpim), parameter :: mxrdnamelength=15, mxnmlnintv=3*mxnradars, mxnmlnlogv=15

      logical :: lINConModLevels, lradarODB, lupsclFA, lhydro, lnhBAL, lDumpFAflds4GRADS, lDumpGFflds4GRADS 
      logical :: lvorfil, lVVscale, lDumpPOB4GRADS, lHD, lTT, lPS, lVV

      integer(kind=jpim) :: vdate,vtime,npools,nradars,nscans,irtype,initNH, verboselev
      integer(kind=jpim) :: nbins(mxnscans*mxnradars),lun4radar(mxnradars), loclist(2*mxnradars), altdlist(mxnradars)
      character(len=mxrdnamelength)  :: radarnames(mxnradars)
      real(kind=jprb)    :: sitref, sitrefe, sipref, sitstep, vcweight, pdfactor, ragobfct
      integer(kind=jpim) :: k0pob, k1pob, i0pob, i1pob, j0pob, j1pob

      namelist/RadarDAbyFAnml/vdate,vtime,nradars,nscans,npools,irtype,initNH,verboselev,&
      radarnames,nbins,lun4radar,&
      lupsclFA,lINConModLevels,lradarODB,lhydro,&
      lDumpFAflds4GRADS, lDumpGFflds4GRADS,&
      lnhBAL, lvorfil, lVVscale, pdfactor, sitref, sitrefe, sipref, sitstep, vcweight, ragobfct

      logical :: lnmltest

      integer(kind=jpim):: nmlrdobs,nmlamdrobs

      namelist/testnml/vdate,vtime,nradars,nscans,npools,irtype,initNH,verboselev,nmlrdobs,nmlamdrobs,&
      radarnames,nbins,lun4radar,&
      lupsclFA,lINConModLevels,lradarODB,lhydro

      namelist/POBnml/vdate,vtime,verboselev,lDumpPOB4GRADS,lDumpGFflds4GRADS,&
      lHD, lTT, lPS, lVV, k0pob, k1pob, i0pob, i1pob, j0pob, j1pob,&
      lnhBAL, lvorfil, lVVscale, pdfactor, sitref, sitrefe, sipref, sitstep, vcweight, ragobfct 

      CONTAINS

      subroutine InitializeNameList(cmode)

      implicit none
   
      character(len=3), intent(in) :: cmode

      vdate=-1
      vtime=-1
      nradars=-1
      nscans=-1
      irtype=-1
      radarnames='X'
      nbins=-999
      lun4radar=-1
      verboselev=-1
      initNH=-1
      lupsclFA=.FALSE.
      lINConModLevels=.FALSE.
      lradarODB=.FALSE.
      lhydro=.FALSE.
      lDumpFAflds4GRADS=.FALSE.
      lDumpGFflds4GRADS=.FALSE.
      npools=-1
      nmlrdobs=-1
      nmlamdrobs=-1

      lnhBAL=.FALSE.
      lvorfil=.FALSE.
      lVVscale=.FALSE.
      sitref=-1.0_jprb
      sitrefe=-1.0_jprb
      sipref=-1.0_jprb
      sitstep=-1.0_jprb
      vcweight=-1.0_jprb
      pdfactor=1.0_jprb
      ragobfct=1.0_jprb

      lnmltest=.FALSE.
      if ( cmode == 'TST' ) then
      lnmltest=.TRUE.
      endif

      if ( cmode == 'BOG' ) then
      loclist=-1
      altdlist=-1
      endif

      if ( cmode == 'POB' ) then
      lDumpPOB4GRADS=.FALSE. 
      lHD=.FALSE.
      lTT=.FALSE.
      lPS=.FALSE. 
      lVV=.FALSE.
      k0pob=-1
      k1pob=-1
      i0pob=-1
      i1pob=-1
      j0pob=-1
      j1pob=-1 
      endif

      end subroutine InitializeNameList 
 
      END MODULE mod_nml
