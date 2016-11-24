if (this%colnames(i)(1:14) == "obsvalue@enda_")then
   read(this%colnames(i)(15:),*) i_tindex
   this%obsvalue_at_enda(i_tindex) = i
end if
if (this%colnames(i)(1:29) == "snow_depth@surfbody_feedback_")then
   read(this%colnames(i)(30:),*) i_tindex
   this%snow_depth_at_surfbody_feedback(i_tindex) = i
end if
if (this%colnames(i)(1:31) == "datum_status@surfbody_feedback_")then
   read(this%colnames(i)(32:),*) i_tindex
   this%datum_status_at_surfbody_feedback(i_tindex) = i
end if
if (this%colnames(i)(1:27) == "fg_depar@surfbody_feedback_")then
   read(this%colnames(i)(28:),*) i_tindex
   this%fg_depar_at_surfbody_feedback(i_tindex) = i
end if
if (this%colnames(i)(1:34) == "datum_sfc_event@surfbody_feedback_")then
   read(this%colnames(i)(35:),*) i_tindex
   this%datum_sfc_event_at_surfbody_feedback(i_tindex) = i
end if
if (this%colnames(i)(1:12) == "qc_pge@enda_")then
   read(this%colnames(i)(13:),*) i_tindex
   this%qc_pge_at_enda(i_tindex) = i
end if
if (this%colnames(i)(1:26) == "fc_step@fcdiagnostic_body_")then
   read(this%colnames(i)(27:),*) i_tindex
   this%fc_step_at_fcdiagnostic_body(i_tindex) = i
end if
if (this%colnames(i)(1:14) == "fg_error@enda_")then
   read(this%colnames(i)(15:),*) i_tindex
   this%fg_error_at_enda(i_tindex) = i
end if
if (this%colnames(i)(1:26) == "datum_tbflag_hires@update_")then
   read(this%colnames(i)(27:),*) i_tindex
   this%datum_tbflag_hires_at_update(i_tindex) = i
end if
if (this%colnames(i)(1:12) == "member@enda_")then
   read(this%colnames(i)(13:),*) i_tindex
   this%member_at_enda(i_tindex) = i
end if
if (this%colnames(i)(1:18) == "datum_status@enda_")then
   read(this%colnames(i)(19:),*) i_tindex
   this%datum_status_at_enda(i_tindex) = i
end if
if (this%colnames(i)(1:19) == "report_event1@enda_")then
   read(this%colnames(i)(20:),*) i_tindex
   this%report_event1_at_enda(i_tindex) = i
end if
if (this%colnames(i)(1:18) == "datum_event1@enda_")then
   read(this%colnames(i)(19:),*) i_tindex
   this%datum_event1_at_enda(i_tindex) = i
end if
if (this%colnames(i)(1:19) == "report_status@enda_")then
   read(this%colnames(i)(20:),*) i_tindex
   this%report_status_at_enda(i_tindex) = i
end if
if (this%colnames(i)(1:12) == "hprior@enkf_")then
   read(this%colnames(i)(13:),*) i_tindex
   this%hprior_at_enkf(i_tindex) = i
end if
if (this%colnames(i)(1:26) == "datum_status_hires@update_")then
   read(this%colnames(i)(27:),*) i_tindex
   this%datum_status_hires_at_update(i_tindex) = i
end if
if (this%colnames(i)(1:22) == "lsm@surfbody_feedback_")then
   read(this%colnames(i)(23:),*) i_tindex
   this%lsm_at_surfbody_feedback(i_tindex) = i
end if
if (this%colnames(i)(1:27) == "an_depar@surfbody_feedback_")then
   read(this%colnames(i)(28:),*) i_tindex
   this%an_depar_at_surfbody_feedback(i_tindex) = i
end if
if (this%colnames(i)(1:12) == "member@enkf_")then
   read(this%colnames(i)(13:),*) i_tindex
   this%member_at_enkf(i_tindex) = i
end if
if (this%colnames(i)(1:14) == "fg_depar@enda_")then
   read(this%colnames(i)(15:),*) i_tindex
   this%fg_depar_at_enda(i_tindex) = i
end if
if (this%colnames(i)(1:19) == "obs_diags_1@update_")then
   read(this%colnames(i)(20:),*) i_tindex
   this%obs_diags_at_update(1,i_tindex) = i
end if
if (this%colnames(i)(1:19) == "obs_diags_2@update_")then
   read(this%colnames(i)(20:),*) i_tindex
   this%obs_diags_at_update(2,i_tindex) = i
end if
if (this%colnames(i)(1:19) == "obs_diags_3@update_")then
   read(this%colnames(i)(20:),*) i_tindex
   this%obs_diags_at_update(3,i_tindex) = i
end if
if (this%colnames(i)(1:15) == "obs_error@enda_")then
   read(this%colnames(i)(16:),*) i_tindex
   this%obs_error_at_enda(i_tindex) = i
end if
if (this%colnames(i)(1:27) == "fc_depar@fcdiagnostic_body_")then
   read(this%colnames(i)(28:),*) i_tindex
   this%fc_depar_at_fcdiagnostic_body(i_tindex) = i
end if
if (this%colnames(i)(1:14) == "an_depar@enda_")then
   read(this%colnames(i)(15:),*) i_tindex
   this%an_depar_at_enda(i_tindex) = i
end if
if (this%colnames(i)(1:13) == "hires@update_")then
   read(this%colnames(i)(14:),*) i_tindex
   this%hires_at_update(i_tindex) = i
end if
if (this%colnames(i)(1:31) == "snow_density@surfbody_feedback_")then
   read(this%colnames(i)(32:),*) i_tindex
   this%snow_density_at_surfbody_feedback(i_tindex) = i
end if
if (this%colnames(i)(1:13) == "lores@update_")then
   read(this%colnames(i)(14:),*) i_tindex
   this%lores_at_update(i_tindex) = i
end if
if (this%colnames(i)(1:14) == "biascorr@enda_")then
   read(this%colnames(i)(15:),*) i_tindex
   this%biascorr_at_enda(i_tindex) = i
end if
if (this%colnames(i)(1:21) == "final_obs_error@enda_")then
   read(this%colnames(i)(22:),*) i_tindex
   this%final_obs_error_at_enda(i_tindex) = i
end if
if (this%colnames(i)(1:16) == "skintemp_1@enda_")then
   read(this%colnames(i)(17:),*) i_tindex
   this%skintemp_at_enda(1,i_tindex) = i
end if
if (this%colnames(i)(1:16) == "skintemp_2@enda_")then
   read(this%colnames(i)(17:),*) i_tindex
   this%skintemp_at_enda(2,i_tindex) = i
end if
if (this%colnames(i)(1:16) == "skintemp_3@enda_")then
   read(this%colnames(i)(17:),*) i_tindex
   this%skintemp_at_enda(3,i_tindex) = i
end if
if (this%colnames(i)(1:16) == "skintemp_4@enda_")then
   read(this%colnames(i)(17:),*) i_tindex
   this%skintemp_at_enda(4,i_tindex) = i
end if
if (this%colnames(i)(1:18) == "datum_anflag@enda_")then
   read(this%colnames(i)(19:),*) i_tindex
   this%datum_anflag_at_enda(i_tindex) = i
end if
if (this%colnames(i)(1:17) == "biascorr_fg@enda_")then
   read(this%colnames(i)(18:),*) i_tindex
   this%biascorr_fg_at_enda(i_tindex) = i
end if
