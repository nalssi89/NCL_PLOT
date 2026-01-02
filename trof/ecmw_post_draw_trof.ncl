ECMWDABA=getenv("ECMWDABA")
ECMWGIFD=getenv("ECMWGIFD")
load "$NCARG_ROOT/lib/ncarg/nclscripts/csm/gsn_code.ncl"
load "$NCARG_ROOT/lib/ncarg/nclscripts/csm/gsn_csm.ncl"
load "$NCARG_ROOT/lib/ncarg/nclscripts/csm/contributed.ncl"
load "$ECMWDABA/kma_contributed.ncl"
load "$ECMWDABA/trough.ncl"

begin

errMsg = NhlGetErrorObjectId()
setvalues errMsg
"errLevel" : "Fatal" ; only print Fatal messages
end setvalues

;; Set Time Environment
  ANLTIM=getenv("ANLTIM")
  timestep=getenv("fff")

  SYY=str_get_cols(ANLTIM,0,3)
  SMM=str_get_cols(ANLTIM,4,5)
  SDD=str_get_cols(ANLTIM,6,7)
  SHH=str_get_cols(ANLTIM,8,9)

  MM = stringtointeger(SMM)

; dir = "/g1/GRIB/MODL/ECMW/T127/"+SYY+SMM+"/"+SDD+SHH+"/"
; dir = "/op/nwp/post/EXTJ/ECMW/OPER/DAIN/"+SYY+SMM+"/"+SDD+SHH+"/"
  dir = "/ndss/ARCV/NWP/GRIB/MODL/ECMW/T127/"+SYY+SMM+"/"+SDD+SHH+"/"
   pr = "e025_v025_nhem_h"+timestep+"."+ANLTIM+"00.gb1"
    a = addfile(dir+pr+".grb1", "r")

; output_path = ECMWGIFD+"/"
; output_path = "/dss2/data/ehcho/MODL/ECMW/GIFD/"+ANLTIM+"/"
; output_path = "/ndss/dss2/data/ehcho/MODL/ECMW/GIFD/"+ANLTIM+"/"
  output_path = "/h3/home/kma/ehcho/WEBD/MODL/ECMW/GIFD/"+ANLTIM+"/"
  output = output_path +"ecmw_asia_trfjet_ft03_pa4_s"+timestep+"_"+ANLTIM

  system("mkdir -p "+output_path)

  u = a->U_GDS0_ISBL({500},::-3,::3)
  v = a->V_GDS0_ISBL({500},::-3,::3)
  if ( MM .ge. 5 .and. MM .le. 10 ) then
  u200 = a->U_GDS0_ISBL({200},::-3,::3)
  v200 = a->V_GDS0_ISBL({200},::-3,::3)
  jetlev = "200"
  else
  u200 = a->U_GDS0_ISBL({300},::-3,::3)
  v200 = a->V_GDS0_ISBL({300},::-3,::3)
  jetlev = "300"
  end if
  
; u925 = a->U_GDS0_ISBL({925},::-3,::3)
; v925 = a->V_GDS0_ISBL({925},::-3,::3)

  u850 = a->U_GDS0_ISBL({850},::-3,::3)
  v850 = a->V_GDS0_ISBL({850},::-3,::3)

;;;; Geopotential Height 
  ght = a->GH_GDS0_ISBL({500},::-3,::3)
  wrf_smooth_2d(ght,3)
 
;;; 700hPa Velocity Potential
  w700= a->W_GDS0_ISBL({700},::-3,::3)*36.

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
; Set Coordinate (Lat, Lon)
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
  lat = a->g0_lat_0(::-3)
  lon = a->g0_lon_1(::3)

  lon@units  = "degrees_east"
  lat@units  = "degrees_north"

  u!0  = "lat"
  u!1  = "lon"
  u&lon  = lon
  u&lat  = lat

  copy_VarCoords(u,v)
  copy_VarCoords(u,u200)
  copy_VarCoords(u,v200)
; copy_VarCoords(u,u925)
; copy_VarCoords(u,v925)
  copy_VarCoords(u,u850)
  copy_VarCoords(u,v850)
  copy_VarCoords(u,ght)
  copy_VarCoords(u,w700)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
;; 500hPa Trough
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
  globflag = 0       ; global (cyclic in longitude data) 1= yes, 0 =no
  smooth = 1   ; number of smoothing passes on wind field. Depend on nature of data (experiment to suit)
  vortmin = 3.0 ;2.5 ; 0.25 minimum curvature vortcity value required from plotting troughs (in units of 10-5 s-1)
  ucutoff = 20.0    ; NO EFFECT for Trough
  ucutoff2 = 12.0 ;;;; 14.0    ; minimum zonal wind speed for plotting troughs (is *-1 for easterly troughs)

; New algoritm
  troff = gtrough(u,v,vortmin,ucutoff,ucutoff2,smooth,globflag)
  troff@_FillValue  = -9999.0
; troff(2,:,:) = where( (troff(2,:,:) .ge. 2.0) .and. (abs(u) .ge. 20.0), troff(2,:,:), -9999.0 )
; troff(2,:,:) = where( (abs(u) .ge. 5.0) .and. (abs(v) .le. 5.0), troff(2,:,:), -9999.0 )
; troff(2,:,:) = where( (abs(u) .ge. 5.0) .or. (abs(v) .le. 5.0), troff(2,:,:), -9999.0 )
; troff(2,:,:) = where( (abs(u) .ge. 15.0), troff(2,:,:), -9999.0 )
; troff(2,:,:) = where( troff(2,:,:) .le. 2.0, troff(2,:,:), -9999.0 )
  
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
;; 200hPa Jet Axis
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
  globflag = 0       ; global (cyclic in longitude data) 1= yes, 0 =no
  smooth = 5   ; number of smoothing passes on wind field. Depend on nature of data (experiment to suit)
  vortmin = 2.5 ; 0.25 minimum curvature vortcity value required from plotting troughs (in units of 10-5 s-1)
  ucutoff =  35.0    ; 12. minimum magnitude of wind speed for plotting jet axes ; 40~60m/s
  ucutoff2 = 0.0    ; minimum zonal wind speed for plotting troughs (is *-1 for easterly troughs)

  troff2 = gtrough(u200,v200,vortmin,ucutoff,ucutoff2,smooth,globflag)
  troff2@_FillValue  = -9999.0

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
;; 925hPa Trough
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
; globflag = 0       ; global (cyclic in longitude data) 1= yes, 0 =no
; smooth = 9  ; number of smoothing passes on wind field. Depend on nature of data (experiment to suit)
; vortmin = 1.0  ; 0.25 minimum curvature vortcity value required from plotting troughs (in units of 10-5 s-1)
; ucutoff = 0.0    ; 12. minimum magnitude of wind speed for plotting jet axes
; ucutoff2 = 5.0   ; minimum zonal wind speed for plotting troughs (is *-1 for easterly troughs)

 ; uwind and vwind are 2d arrays of zonal and meridional wind

; troff3 = gtrough(u925,v925,vortmin,ucutoff,ucutoff2,smooth,globflag)
; troff3@_FillValue  = -9999.0

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
;; 850hPa Jet Axis
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
  globflag = 0       ; global (cyclic in longitude data) 1= yes, 0 =no
  smooth = 30  ; number of smoothing passes on wind field. Depend on nature of data (experiment to suit)
  vortmin = 1.0 ; 0.25 minimum curvature vortcity value required from plotting troughs (in units of 10-5 s-1)
  ucutoff = 12.5    ; 12. minimum magnitude of wind speed for plotting jet axes
  ucutoff2 = 10.0   ; minimum zonal wind speed for plotting troughs (is *-1 for easterly troughs)

 ; uwind and vwind are 2d arrays of zonal and meridional wind

  troff3 = gtrough(u850,v850,vortmin,ucutoff,ucutoff2,smooth,globflag)
  troff3@_FillValue  = -9999.0


;;========================================================
;;========================================================
;; PLOT
;;========================================================
;;========================================================
  type = "png"
  type@wkWidth  = 1000
  type@wkHeight = 1000
  wks = gsn_open_wks(type,output)
  gsn_define_colormap(wks, "WhiteYellowOrangeRed")

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
; 1. Set Resources
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
  res = True
; res@vpWidthF  = 0.995
  res@vpWidthF  = 0.900
  res@vpHeightF = 1.000
  res@vpXF      = 0.003
  res@vpYF      = 1.000

  res@gsnDraw  = False
  res@gsnFrame = False

  res@tfDoNDCOverlay = False    ; if RDPS, Set True!!!!
  res@gsnAddCyclic = False
; res@amOn = False

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
; 2. Coastline & Map Set
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
  res@mpOutlineBoundarySets = "National"
  res@mpNationalLineColor = "gray35"            ; black color
  res@mpGeophysicalLineThicknessF = 2.5
  res@mpGeophysicalLineColor = "gray25"

  res@mpPerimOn    = True
  res@mpPerimLineThicknessF          = 3.0            ;;
  res@mpPerimDrawOrder    = "PostDraw"
  res@mpGridAndLimbOn = True
  res@mpOutlineOn = True
  res@mpGridLineDashPattern = 2
  res@mpGridLineDashSegLenF          = 0.10           ;; dash line density
  res@mpGridSpacingF = 10.0
  res@mpDataBaseVersion  ="MediumRes"
; res@mpDataSetName      = "Earth..4"
  res@mpFillOn           = True
  res@mpLandFillColor                = "lightyellow"  ;; Land Area Color
  res@mpOceanFillColor               = "lightcyan"    ;; Ocean Area Color

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
; 3. Map Projection & Plot Area
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
  res@mpLimitMode          = "Corners"     ; limit map via lat/lon
  res@mpLeftCornerLatF     = 1.1028
  res@mpRightCornerLatF    = 55.1194
  res@mpLeftCornerLonF     = 84.0223
  res@mpRightCornerLonF    = 199.422

  res@mpProjection ="LambertConformal"
  res@mpLambertParallel1F  = 30.0
  res@mpLambertParallel2F  = 60.0
  res@mpLambertMeridianF   = 126.0

;================================================================
  plot = gsn_csm_map(wks,res) ;;;; MAP

;; Draw latitude and longitude text label inside plot area

  lat_txt        = ispan(10,50,10)
  lon_txt        = ispan(50,190,10)

  res@tmYRValues = lat_txt
  res@tmYLValues = lat_txt
  res@tmXTValues = lon_txt
  res@tmXBValues = lon_txt

  nyv = dimsizes(res@tmYRValues)
  nxv = dimsizes(res@tmXTValues)

  res@amOn = False

  x              = new(nxv,float)
  y              = new(nyv, float)
  xlabels        = new(nxv,string)
  ylabels        = new(nyv, string)
  latlong_txt1   = new(nxv,graphic)
  latlong_txt2   = new(nyv,graphic)

  plot = add_map_latlongTXT(wks,plot,res)   ;; function in kma_contributed.ncl

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
; 4. Set Contour
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
  res1 = res
  res1@cnInfoLabelOn = False
  res1@cnLevelSelectionMode = "ExplicitLevels"
  res1@cnLevels =(/0.,2.,4.,6.,8.,10.,12.,14.,16.,18.,20./)
  res1@cnFillColors =(/-1,20,40,60,80,100,120,140,160,180,200,220/)
  res1@cnLevelFlags =(/"LineAndLabel","NoLine","LineOnly","NoLine","LineOnly", \
                       "NoLine","LineOnly","NoLine","LineOnly","NoLine","LineOnly"/)
  res1@cnFillOn = True
  res1@cnLinesOn = True
  res1@cnLineColor = "Black"
  res1@cnLineLabelsOn = True
  res1@cnLineLabelFontHeightF = 0.006

  res1@cnHighLabelFont = 18
  res1@cnHighUseLineLabelRes = False
  res1@cnHighLabelFontColor = 1
  res1@cnHighLabelBackgroundColor = -1
  res1@cnHighLabelFontHeightF = 0.0025
  res1@cnHighLabelFontThicknessF = 1
  res1@cnHighLabelString ="Z~F26~"
  res1@cnHighLabelsOn = True
  res1@cnLowLabelFont = 18
  res1@cnLowLabelFontColor = 1
  res1@cnLowLabelBackgroundColor = -1
  res1@cnLowLabelFontHeightF = 0.0025
  res1@cnLowLabelFontThicknessF = 1
  res1@cnLowLabelString ="Z~F26~"
  res1@cnLowLabelsOn = True

  res1@cnConstFLabelOn = False
  res1@lbOrientation = "Vertical"
  res1@pmLabelBarSide = "Right"
  res1@pmLabelBarWidthF = 0.04
  res1@pmLabelBarOrthogonalPosF = 0.01
  res1@cnLabelBarEndStyle = "ExcludeOuterBoxes"
  res1@lbLabelFontHeightF = 0.010

  curvor_plot = gsn_csm_contour(wks,troff(6,:,:),res1)            ;; cuvor

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
; 5. OtherResouces(1)
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
  res2 = True
  res2@gsnDraw  = False
  res2@gsnFrame = False
  res2@cnLinesOn = True
  res2@cnLineLabelsOn = False
  res2@cnInfoLabelOn = False
  res2@cnFillOn = False
  res2@cnLevelSelectionMode = "ExplicitLevels"
  res2@cnLevels =(/ 0.0 /)
  res2@cnLineThicknessF = 7.
  res2@cnLineColor = "Black"

  trof500_plot = gsn_csm_contour(wks,troff(2,:,:),res2)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
; 6. OtherResouces(3)
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
  res3 = True
  res3@gsnDraw  = False
  res3@gsnFrame = False
  res3@cnLinesOn = True
  res3@cnLineLabelsOn = False
  res3@cnInfoLabelOn = False
  res3@cnFillOn = False
  res3@cnLevelSelectionMode = "ExplicitLevels"
  res3@cnLevels =(/ 0.0 /)
  res3@cnLineColor = "Red"
  res3@cnLineThicknessF = 9.

  jet200_plot = gsn_csm_contour(wks,troff2(3,:,:),res3)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
; 6. OtherResouces(4)
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
  res4 = True
  res4@gsnDraw  = False
  res4@gsnFrame = False
  res4@cnLinesOn = True
  res4@cnLineLabelsOn = False
  res4@cnInfoLabelOn = False
  res4@cnFillOn = False
  res4@cnLevelSelectionMode = "ExplicitLevels"
  res4@cnLevels =(/ 0.0 /)
  res4@cnLineColor = "green"
; res4@cnLineColor = "darkorange"
  res4@cnLineThicknessF = 5.

  trofw850_plot = gsn_csm_contour(wks,troff3(3,:,:),res4)

  delete(res4)
;================================================================
; plot contour for 700hPa vertical velocity
;================================================================
;
  res6 = res
  res6@gsnDraw  = False
  res6@gsnFrame = False
  res6@cnInfoLabelOn = False
  res6@cnLineLabelsOn      = False
  res6@cnFillOn = False
; res6@cnFillDrawOrder = "PostDraw"
  res6@cnFillOn = False
  res6@cnLevelSelectionMode = "ExplicitLevels"
  res6@cnLevels =(/-20./)
; res6@cnLineLabelsOn      = False
  res6@cnLineColor = "orangered1"
  res6@cnLineThicknessF = 4.0
  res6@cnLineDashPattern = 2
  res6@cnLineDashSegLenF = 0.07
  res6@gsnLeftString   = ""
  res6@gsnRightString  = ""
  res6@cnLineLabelFontHeightF = 0.004 ; 0.007
  res6@cnLineLabelFontColor   = "orangered1"

  w700=smth9(w700,0.5,0.25,False)
; wrf_smooth_2d(w700,6)
  w700_plot = gsn_csm_contour(wks,w700,res6)

  delete(w700)
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
; 6. OtherResouces(4)
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
  res7 = True
  res7@gsnDraw  = False
  res7@gsnFrame = False
  res7@cnLinesOn = True
  res7@cnLineLabelsOn = False
  res7@cnInfoLabelOn = False
  res7@cnFillOn = False
  res7@cnLevelSelectionMode = "ExplicitLevels"
  res7@cnLevels =(/ 0.0 /)
  res7@cnLineColor = "darkorange"
  res7@cnLineThicknessF = 5.

  trofe850_plot = gsn_csm_contour(wks,troff3(0,:,:),res7)

  delete(res7)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
; 6. OtherResouces(5)
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
  res5 = True
  res5 = res
  ; resource for GPH
  res5@cnInfoLabelOn = False
  res5@cnLineLabelPlacementMode = "Constant"
  res5@cnInfoLabelOrthogonalPosF = 0.07
  res5@cnExplicitLineLabelsOn = True
  res5@cnLineLabelInterval =1
  res5@cnMonoLineThickness = False
  res5@cnLineColor = "navyblue"
  res5@cnFillOn = False
  res5@cnLevelSelectionMode = "ExplicitLevels"

  res5@cnHighLabelFont = 26
  res5@cnHighUseLineLabelRes = False
  res5@cnHighLabelFontColor = "Black"
  res5@cnHighLabelBackgroundColor = -1
  res5@cnHighLabelFontHeightF = 0.012
  res5@cnHighLabelFontThicknessF = 1
  res5@cnHighLabelString ="~V30~H~B~~C~~V20~~H-10~~F22~$ZDV$~E~~F26~~N~"
  res5@cnHighLabelFormat =";0.1f"
  res5@cnHighLabelsOn = True

  res5@cnLowLabelFont = 26
  res5@cnLowLabelFontColor = "Red"
  res5@cnLowLabelBackgroundColor = -1
  res5@cnLowLabelFontHeightF = 0.012
  res5@cnLowLabelFontThicknessF = 1
  res5@cnLowLabelString ="~V30~L~B~~C~~V20~~H-10~~F22~$ZDV$~E~~F26~~N~"
  res5@cnLowLabelFormat =";0.1f"
  res5@cnLowLabelsOn = True

  res5@cnLineLabelFontHeightF = 0.007
  res5@cnLineLabelFontColor = "navyblue"     ; 231

;generate level values and set line thickness
  levels = new(21,float)
  levelLabels = new(21,string)
  linethicknesses = new(21,float)

  linetype = new(2,integer)
  linetype(0) = 1
  linetype(1) = 0

  do i3 = 0,20
     levels(i3)  = i3 *60. + 4860.0
     linethicknesses(i3) =  (linetype(mod(i3,2))*1.5) +1.5
     check_label = mod(i3,2)
     if ( check_label  .eq. 0 ) then
        levelLabels(i3) = sprintf("%4.0f",levels(i3))
     else
        levelLabels(i3) = ""
     end if
  end do
; set contour level and line thickness for GPH contours
  res5@cnLevels = levels
  res5@cnLineThicknesses = linethicknesses
  res5@cnLineLabelStrings = levelLabels
  res5@amOn = False

  gph500_plot = gsn_csm_contour(wks,ght(:,:),res5)
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
; Plot text information
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
  getvalues plot
    "vpWidthF"  : vpw
    "vpHeightF" : vph
    "vpXF"      : vpx
    "vpYF"      : vpy
  end getvalues

  ib   = 1.0-vph-(1.0-vpy)-0.003  ;; bottom y-point
  itop = vpy                      ;; top    y-point
  ir   = vpw                      ;; right  x-point
  il   = vpx

  run_date=ANLTIM

  utc_date = DateText(run_date,"UTC")
  kst_date = DateText(GMT2KST(run_date),"KST")

  a_hour ="+" + timestep

;;;  Title
  amres = True
  amres@txFontHeightF = 0.014
  amres@txFont = 26
  amres@txFontColor = "Black"
  amres@txJust ="BottomLeft"
; gsn_text_ndc(wks,"Trough(500hPa,925hPa), "+jetlev+"Pa Jet(>40m/s), Curvature Vorticity(10~S~-5~N~/s)",il,itop,amres)
  gsn_text_ndc(wks,"Trough(500hPa), "+jetlev+"Pa Jet, Cur. Vor.(10~S~-5~N~/s), LLJ(green), w700(dot)",il,itop,amres)
  amres@txJust ="BottomRight"
  gsn_text_ndc(wks,"ECMWF(T1279 16km L137)",ir,itop,amres)

;;;  Time Label
  valid_date = DateCalcPlus(run_date,stringtointeger(timestep))         ;; new func
  valid_utc  = DateText(valid_date,"UTC")
  init_utc   = DateText(run_date,"UTC")
  valid_kst  = DateText(GMT2KST(valid_date),"KST")
  init_kst   = DateText(GMT2KST(run_date),"KST")

  amres@txFont = 21
  amres@txFontHeightF = 0.012
;; UTC
  amres@txFontColor = "Red"
  amres@txJust ="TopRight"
  gsn_text_ndc(wks,"VALID: "+valid_utc+"("+a_hour+"h)",il+0.27,ib,amres)
  gsn_text_ndc(wks,"TIME: "+init_utc,ir,ib,amres)
;; KST
  amres@txFontColor = "Black"
  gsn_text_ndc(wks,valid_kst+"("+a_hour+"h)",il+0.27,ib-0.020,amres)
  gsn_text_ndc(wks,init_kst,ir,ib-0.020,amres)

  delete(amres)

;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;
; 7. Finally Plot
;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;;

  overlay(plot,curvor_plot)
  overlay(plot,trof500_plot)
  overlay(plot,trofw850_plot)
  overlay(plot,jet200_plot)
  overlay(plot,gph500_plot)
  overlay(plot,w700_plot)
; overlay(plot,trofe925_plot)

  draw(plot)
  frame(wks)
        system("convert -trim -density 88 +repage "+output+".png "+output+".gif")
        system("rm -f "+output+".png")

end

