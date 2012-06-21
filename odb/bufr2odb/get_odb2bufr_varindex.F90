       subroutine get_odb2bufr_varindex(h)
#include "tsmbkind.h"
!
!
!**** *get_odb2bufr_varindex*
!
!
!     Purpose.
!     --------
!
! 
!
!
!**   Interface.
!     ----------
!
!
!     Method.
!     -------
!
!
!
!
!
!     Externals.
!     ----------
!
!
!
!     Reference.
!     ----------
!
!
!
!     Author.
!     -------
!
!          M. Dragosavac    *ECMWF*       
!
!
!     Modifications.
!     --------------
!
!          NONE.
!---------------------------------------------------------------------------

USE odb_module
USE odb2bufr_varindex_module

      implicit none

 INTEGER_M, intent(in)  :: h

 INTEGER_M              :: rc

!   !-- Get ODBtable components indices for hdr

!-- Get ODBtable components indices for hdr

    hdrname=' '
    hdrname( 1)='subtype@hdr'
    hdrname( 2)='bufrtype@hdr'
    hdrname( 3)='date@hdr'
    hdrname( 4)='time@hdr'
    hdrname( 5)='statid@hdr'
    hdrname( 6)='rdbflag@hdr'
    hdrname( 7)='lat@hdr'
    hdrname( 8)='lon@hdr'
    hdrname( 9)='numlev@hdr'
    hdrname(10)='varno_presence@hdr'
    hdrname(11)='linkoffset(bufr)@hdr'
    hdrname(12)='linkoffset(body)@hdr'
    hdrname(13)='seqno@hdr'
    hdrname(14)='subsetno@hdr'
    hdrname(15)='stalt@hdr'
    hdrname(16)='anemoht@hdr'
    hdrname(17)='linkoffset(errstat)@hdr'
    hdrname(18)='event1@hdr'
    hdrname(19)='blacklist@hdr'
    hdrname(20)='status@hdr'
    hdrname(21)='event2@hdr'
    hdrname(22)='station_type@hdr'
    hdrname(23)='sensor@hdr'
    hdrname(24)='satinst@hdr'
    hdrname(25)='satname_1@hdr'
    hdrname(26)='satname_2@hdr'


    rc = ODB_varindex(h, 'fb_gethdr',hdrname(1:hdrlen), hdridx(1:hdrlen))

    i_subtype       = hdridx(1)
    i_bufrtype      = hdridx(2)
    i_date          = hdridx(3)
    i_time          = hdridx(4)
    i_statid        = hdridx(5)
    i_rdbflag       = hdridx(6)
    i_lat           = hdridx(7)
    i_lon           = hdridx(8)
    i_numlev        = hdridx(9)
    i_varno_presence= hdridx(10)
    i_bufr          = hdridx(11)
    i_body          = hdridx(12)
    i_seqno         = hdridx(13)
    i_subsetno      = hdridx(14)
    i_stalt         = hdridx(15)
    i_anemoht       = hdridx(16)
    i_errstat       = hdridx(17)
    i_event1        = hdridx(18)
    i_blacklist     = hdridx(19)
    i_status        = hdridx(20)
    i_event2        = hdridx(21)
    i_station_type  = hdridx(22)
    i_sensor        = hdridx(23)
    i_satinst       = hdridx(24)
    i_satname_1     = hdridx(25)
    i_satname_2     = hdridx(26)




!-- Get ODBtable components indices for body

    bodyname=' '
    bodyname( 1)='varno@body'
    bodyname( 2)='vertco_type@body'
    bodyname( 3)='rdbflag@body'
    bodyname( 4)='anflag@body'
    bodyname( 5)='status@body'
    bodyname( 6)='event1@body'
    bodyname( 7)='blacklist@body'
    bodyname( 8)='entryno@body'
    bodyname( 9)='press@body'
    bodyname(10)='press_rl@body'
    bodyname(11)='obsvalue@body'
    bodyname(12)='aux1@body'
    bodyname(13)='event2@body'
    bodyname(14)='ppcode@body'
    bodyname(15)='level@body'
    bodyname(16)='an_depar@body'
    bodyname(17)='fg_depar@body'
    bodyname(18)='fg_check_1@body'
    bodyname(19)='fg_check_2@body'

    rc = ODB_varindex(h, 'fb_getbody', bodyname(1:bodylen), bodyidx(1:bodylen))

    j_varno      =bodyidx( 1)
    j_vertco_type=bodyidx( 2)
    j_rdbflag    =bodyidx( 3)
    j_anflag     =bodyidx( 4)
    j_status     =bodyidx( 5)
    j_event1     =bodyidx( 6)
    j_blacklist  =bodyidx( 7)
    j_entryno    =bodyidx( 8)
    j_press      =bodyidx( 9)
    j_press_rl   =bodyidx(10)
    j_obsvalue   =bodyidx(11)
    j_aux1       =bodyidx(12)
    j_event2     =bodyidx(13)
    j_ppcode     =bodyidx(14)
    j_level      =bodyidx(15)
    j_an_depar   =bodyidx(16)
    j_fg_depar   =bodyidx(17)
    j_fg_check_1 =bodyidx(18)
    j_fg_check_2 =bodyidx(19)


!-- Get ODBtable components for errstat

    errstatname=' '
    errstatname( 1)='final_obs_error@errstat'
    errstatname( 2)='obs_error@errstat'
    errstatname( 3)='repres_error@errstat'
    errstatname( 4)='pers_error@errstat'
    errstatname( 5)='fg_error@errstat'

    rc = ODB_varindex(h, 'fb_geterrstat', errstatname(1:errstatlen), errstatidx(1:errstatlen))

    m_final_obs_error = errstatidx( 1)
    m_obs_error       = errstatidx( 2)
    m_repres_error    = errstatidx( 3)
    m_pers_error      = errstatidx( 4)
    m_fg_error        = errstatidx( 5)



!-- Get ODBtable components for update

    update_1name=' '
    update_1name( 1)='initial@update_1'
    update_1name( 2)='hires@update_1'
    update_1name( 3)='lores@update_1'
    update_1name( 4)='final@update_1'

    rc = ODB_varindex(h, 'fb_getupdate_1', update_1name(1:update_1len), update_1idx(1:update_1len))

    k_initial= update_1idx(1)
    k_hires  = update_1idx(2)
    k_lores  = update_1idx(3)
    k_final  = update_1idx(4)

    update_2name=' '
    update_2name( 1)='initial@update_2'
    update_2name( 2)='hires@update_2'
    update_2name( 3)='lores@update_2'
    update_2name( 4)='final@update_2'

    rc = ODB_varindex(h, 'fb_getupdate_2', update_2name(1:update_2len), update_2idx(1:update_2len))

    l_initial= update_2idx(1)
    l_hires  = update_2idx(2)
    l_lores  = update_2idx(3)
    l_final  = update_2idx(4)

    update_3name=' '
    update_3name( 1)='initial@update_3'
    update_3name( 2)='hires@update_3'
    update_3name( 3)='lores@update_3'
    update_3name( 4)='final@update_3'

    rc = ODB_varindex(h, 'fb_getupdate_3', update_3name(1:update_3len), update_3idx(1:update_3len))

    n_initial= update_3idx(1)
    n_hires  = update_3idx(2)
    n_lores  = update_3idx(3)
    n_final  = update_3idx(4)


!   satobname=' '
!   satobname( 1)='comp_method@satob'
!   satobname( 2)='instdata@satob'
!   satobname( 3)='dataproc@satob'
!   satobname( 4)='p_old@satob'
!   satobname( 5)='u_old@satob'
!   satobname( 6)='v_old@satob'

!   rc = ODB_varindex(h, 'fb_getsatob', satobname(1:satoblen), satobidx(1:satoblen))

!   m_comp_method= satobidx(1)
!   m_instdata   = satobidx(2)
!   m_dataproc   = satobidx(3)
!   m_p_old      = satobidx(4)
!   m_u_old      = satobidx(5)
!   m_v_old      = satobidx(6)


end subroutine get_odb2bufr_varindex
