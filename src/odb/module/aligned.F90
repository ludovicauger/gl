!-----------------------------------------------------------------------------------------
! routine to figure out whether two tables are aligned in odb1
! Hans Hersbach

module aligned

contains

function odb1_aligned(table1,table2)

  implicit none

  logical            :: odb1_aligned
  character(len=128) :: table1,table2

  odb1_aligned= ( trim(table1) == trim(table2) ) ! a table is aligned with itself 

  if ( odb1_align    (table1) .and. odb1_align    (table2) ) odb1_aligned=.true.
  if ( odb1_onelooper(table1) .and. odb1_onelooper(table2) ) odb1_aligned=.true.

end function odb1_aligned

!-----------------------------------------------------------------------------------------

function table_compare(table1,table2)

  implicit none

  logical            :: table_compare
  character(len=*) :: table1,table2

  table_compare=.false.
  if ( trim(table1) == trim(table2) ) table_compare=.true.
! Still have to work on wild charts

end function table_compare

!-----------------------------------------------------------------------------------------

function odb1_align(table)
! To be automatically generated from ECMA.ddl file

  implicit none
  logical            :: odb1_align
  character(len=128) :: table
  logical            :: lcomp

  lcomp=.false.

  if (table_compare(table,"@body")                   ) lcomp=.true.
  if (table_compare(table,"@errstat")                ) lcomp=.true.
  if (table_compare(table,"@enk")                    ) lcomp=.true.
  if (table_compare(table,"@update_*")               ) lcomp=.true.
  if (table_compare(table,"@fcdiagnostic_body_*")    ) lcomp=.true.
  if (table_compare(table,"@conv_body")              ) lcomp=.true.
  if (table_compare(table,"@scatt_body")             ) lcomp=.true.
  if (table_compare(table,"@ssmi_body")              ) lcomp=.true.
  if (table_compare(table,"@gbrad_body")             ) lcomp=.true.
  if (table_compare(table,"@radar_body")             ) lcomp=.true.
  if (table_compare(table,"@resat_averaging_kernel") ) lcomp=.true.
  if (table_compare(table,"@auxiliary_body")         ) lcomp=.true.
  if (table_compare(table,"@allsky_body")            ) lcomp=.true.
  if (table_compare(table,"@radiance_body")          ) lcomp=.true.
  if (table_compare(table,"@gnssro_body")            ) lcomp=.true.

  odb1_align=lcomp

end function odb1_align

!-----------------------------------------------------------------------------------------

function odb1_onelooper(table)
! To be automatically generated from ECMA.ddl file

  implicit none
  logical            :: odb1_onelooper
  character(len=128) :: table
  logical            :: lcomp

  lcomp=.false.

  if (table_compare(table,"@hdr")                           ) lcomp=.true.
  if (table_compare(table,"@fcdiagnostic")                  ) lcomp=.true.
  if (table_compare(table,"@index")                         ) lcomp=.true.
  if (table_compare(table,"@auxiliary")                     ) lcomp=.true.
  if (table_compare(table,"@sat")                           ) lcomp=.true.
  if (table_compare(table,"@modsurf")                       ) lcomp=.true.
  if (table_compare(table,"@gbrad")                         ) lcomp=.true.
  if (table_compare(table,"@conv")                          ) lcomp=.true.
  if (table_compare(table,"@radiance")                      ) lcomp=.true.
  if (table_compare(table,"@ssmi")                          ) lcomp=.true.
  if (table_compare(table,"@scatt")                         ) lcomp=.true.
  if (table_compare(table,"@satob")                         ) lcomp=.true.
  if (table_compare(table,"@resat")                         ) lcomp=.true.
  if (table_compare(table,"@limb")                          ) lcomp=.true.
  if (table_compare(table,"@radar")                         ) lcomp=.true.
  if (table_compare(table,"@radar_station")                 ) lcomp=.true.
  if (table_compare(table,"@smos")                          ) lcomp=.true.
  if (table_compare(table,"@gnssro")                        ) lcomp=.true.
  if (table_compare(table,"@allsky")                        ) lcomp=.true.
  if (table_compare(table,"@cloud_sink")                    ) lcomp=.true.
  if (table_compare(table,"@collocated_imager_information") ) lcomp=.true.
  if (table_compare(table,"@surfemiss")                     ) lcomp=.true.

  odb1_onelooper=lcomp

end function odb1_onelooper

!-----------------------------------------------------------------------------------------

end module aligned
!-----------------------------------------------------------------------------------------
