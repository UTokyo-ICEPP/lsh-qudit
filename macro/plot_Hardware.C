bool fEmulator=false;
bool fUpdateFigure=true;
TLegend *tl;
TText *ttx;
TText *txP;
TF1 *f1;
double dt=1.25;
TCanvas *c0;
const int nSite=4;
//TGraph *grSim[nSite];
TGraphErrors *grQnx_dep1[nSite+1];
TGraphErrors *grQnx_dep2[nSite+1];
TGraphErrors *grQnx_dep3[nSite+1];
TGraphErrors *grQnx_dep2_fit[nSite+1];
TGraphErrors *grQnx_dep3_fit[nSite+1];
TGraph *grQnx_deplin[nSite];
TGraph *grQnx_post[nSite];
TGraphAsymmErrors *grDiscard;
TH1D *hAll;
TH1D *hPass;
TGraph *grRemain;
TH2D *hFrame;
TH2D *hRatioFrame;
TPad *pad1[2];
const int MyCol[4] = {EColor::kRed, EColor::kOrange, EColor::kGreen+1, EColor::kBlue};

const int nObs=5;
const int nStep=6;
//const int nStep=4;
TH1D *hSim[nObs];
TH1D *hRaw[nObs];
TH1D *hPost[nObs];

TH1D *hDiff[3];
TH1D *hDiff_Sigma[3];
TH1D *hDiff_Ratio[3];

int nCounts_Raw;
double eRMSCov_Raw;
double Cov01_Raw[nStep];
double Cov02_Raw[nStep];
double Cov12_Raw[nStep];

int nCounts_Post;
double eRMSCov_Post;
double Cov01_Post[nStep];
double Cov02_Post[nStep];
double Cov12_Post[nStep];

double vRMS_Raw;
double vRMS_Dep;
double vRMS_Post;
double eRMS_Raw;
double eRMS_Dep;
double eRMS_Post;

double vRaw[nObs][nStep+1];
double eRaw[nObs][nStep+1];

double vQnx_dep1[nObs][nStep+1];
double eQnx_dep1[nObs][nStep+1];
double vQnx_dep2[nObs][nStep+1];
double eQnx_dep2[nObs][nStep+1];
double vQnx_dep2_fit[nObs][nStep+1];
double eQnx_dep2_fit[nObs][nStep+1];
double vQnx_dep3[nObs][nStep+1];
double eQnx_dep3[nObs][nStep+1];
double vQnx_dep3_fit[nObs][nStep+1];
double eQnx_dep3_fit[nObs][nStep+1];
double vDiscard[nStep+1];
TGraphErrors *grRaw_Ratio[nObs];
TGraphErrors *grPost_Ratio[nObs];
TGraphErrors *grQnx_dep2_Ratio[nObs];

double vSim[nObs][nStep+1] = {};
double vPost[5][nStep+1];
double ePost[nObs][nStep+1];

double vPdep1[nObs][nStep+1];
double ePdep1[nObs][nStep+1];

double vPdep2[nObs][nStep+1];
double ePdep2[nObs][nStep+1];
double vPdep2_fit[nObs][nStep+1];
double ePdep2_fit[nObs][nStep+1];

double vPdep3[nObs][nStep+1];
double ePdep3[nObs][nStep+1];
double vPdep3_fit[nObs][nStep+1];
double ePdep3_fit[nObs][nStep+1];

TGraphErrors *grPdep1[nObs];
TGraphErrors *grPdep2[nObs];
TGraphErrors *grPdep3[nObs];

TGraphErrors *grSim[5];
TGraphErrors *grRaw[nObs];
TGraphErrors *grPost[5];

TH1D *h1;
ifstream ifs;

double N_L0,N_L1,N_L2,N_Lfix;
double N_R0,N_R1,N_R2,N_Rfix;
double sumNi,sumNo;
int anc,counts;
double vIn[nObs];

const double ccc[nObs] = {3./16., 10./16., 2.0, 10./16., 0.5};

const string PDFName="../PDF/Figure_H2-2.pdf";
int InitSetup(void);
int LoadMainResults(void);
int LoadZeroInit(void);
int LoadPairResults(void);
int LoadSimResults(void);

int plot_Hardware(void){
  // Initial Setup
  if(LoadSimResults() != 0) return -1;
  InitSetup();
  
  LoadZeroInit();
  
  // Load Main Results
  LoadMainResults();  

  hFrame = new TH2D("hFrame", ";Number of Trotter Steps;Discard Rate", 50, -0.5, nStep+0.5, 50, 0.0, 1.0);
  hFrame->GetYaxis()->SetNdivisions(408);
  hFrame->GetXaxis()->SetNdivisions(7);
  c0->Print(Form("%s[", PDFName.c_str()), "pdf");
  hFrame->Draw();
  grDiscard->SetMarkerStyle(8);
  grDiscard->SetMarkerSize(2.0);
  grDiscard->SetLineColor(kBlack);
  grDiscard->SetLineWidth(2);
  for(int i=0;i<nStep+1;i++){
    grDiscard->SetPointEXhigh(i, 0.0);
    grDiscard->SetPointEXlow(i, 0.0);
  }
  grDiscard->Draw("sameP");

  c0->SetRightMargin(0.05+0.05);
  c0->SetLeftMargin(0.16-0.05);
  hFrame->GetYaxis()->SetTitleOffset(1.0);
  gPad->SetTicky(0);
  gPad->Update();
  
  grRemain->SetMarkerStyle(33);
  grRemain->SetMarkerSize(2.0);
  grRemain->SetMarkerColor(kRed);
  double rightmax=500.0;
  double scale=1.0/rightmax;
  double xmax = gPad->GetUxmax();
  double ymin = gPad->GetUymin();
  double ymax = gPad->GetUymax();
  TGaxis *axis = new TGaxis(xmax, ymin, xmax, ymax, 0, rightmax, 510, "+L");    
  axis->SetLineColor(kRed); 
  axis->SetLabelColor(kRed);
  axis->SetTitleColor(kRed);
  axis->SetTitle("Remaining shots");
  axis->Draw();

  for(int iStep=0;iStep<nStep+1;iStep++){
    grRemain->SetPoint(iStep, iStep, grRemain->GetPointY(iStep)*scale);
  }
  grRemain->Draw("sameP");
  if(fUpdateFigure) c0->SaveAs("../PDF/H2-2_DiscardRate.pdf");
  c0->Print(Form("%s", PDFName.c_str()), "pdf");
  
  gPad->SetTicky(1);
  c0->SetRightMargin(0.05);
  c0->SetLeftMargin(0.16);
  
  cout << "Discard rate: " << endl;
  for(int i=0;i<nStep+1;i++){
    cout << i << " step: " << grDiscard->GetPointY(i) << " + " << grDiscard->GetErrorYhigh(i) << " - " << grDiscard->GetErrorYlow(i) << endl;
  }

  delete hFrame; hFrame=NULL;
  hFrame = new TH2D("hFrame", ";Number of Trotter Steps;Depolarizing Noise Parameter", 50, -0.5, nStep+0.5, 50, 0.0, 1.0);
  hFrame->GetYaxis()->SetNdivisions(408);
  hFrame->GetXaxis()->SetNdivisions(7);
  hFrame->Draw();

  tl = new TLegend(0.58-0.38, 0.68+0.02, 0.92-0.48, 0.92-0.03);
  for(int j=0;j<3;j++){
    grPdep2[j]->Draw("sameEP");
    tl->AddEntry(grPdep2[j], Form("#it{p} for #it{H_{E}}(%d)", j), "P");
    tl->SetBorderSize(0);
    tl->SetTextSize(0.045);
  }
  tl->Draw();
  if(fEmulator) txP->Draw();
  if(fUpdateFigure) c0->SaveAs("../PDF/H2-2_NoiseProb.pdf");
  c0->Print(Form("%s", PDFName.c_str()), "pdf");

  for(int iStep=0;iStep<nStep;iStep++){
    for(int j=0;j<nObs;j++){
      double vObs = vRaw[j][iStep+1];
      double eObs = eRaw[j][iStep+1];
      double vP = vPdep2[j][iStep];
      double eP = ePdep2[j][iStep];
      
      vQnx_dep2[j][iStep] = (vObs - ccc[j])/(1.0 - vP) + ccc[j];
      eQnx_dep2[j][iStep] = sqrt(TMath::Power((eObs)/(1.0 - vP), 2) +
				 (TMath::Power(vObs - ccc[j], 2)*eP*eP)/(TMath::Power(1.0 - vP, 4)));

      grQnx_dep2[j]->SetPoint(iStep, dt*(iStep+1), vQnx_dep2[j][iStep]);
      grQnx_dep2[j]->SetPointError(iStep, 0.0, eQnx_dep2[j][iStep]);
    }// for j
  }// for iStep

  for(int iStep=0;iStep<nStep;iStep++){
    for(int j=0;j<3;j++){
      vRMS_Raw  += TMath::Power(grRaw[j]->GetPointY(iStep+1) - vSim[j][iStep+1], 2);
      vRMS_Dep  += TMath::Power(grQnx_dep2[j]->GetPointY(iStep) - vSim[j][iStep+1], 2);
      vRMS_Post += TMath::Power(grPost[j]->GetPointY(iStep+1) - vSim[j][iStep+1], 2);
    }// for j
  }// for iStep
  vRMS_Raw  = sqrt(vRMS_Raw/18.0);
  vRMS_Dep  = sqrt(vRMS_Dep/18.0);
  vRMS_Post = sqrt(vRMS_Post/18.0);

  for(int iStep=0;iStep<nStep;iStep++){
    for(int j=0;j<3;j++){
      eRMS_Raw  += TMath::Power(grRaw[j]->GetPointY(iStep+1) - vSim[j][iStep+1], 2)*TMath::Power(grRaw[j]->GetErrorY(iStep+1), 2);
      eRMS_Dep  += TMath::Power(grQnx_dep2[j]->GetPointY(iStep) - vSim[j][iStep+1], 2)*TMath::Power(grQnx_dep2[j]->GetErrorY(iStep), 2);
      eRMS_Post += TMath::Power(grPost[j]->GetPointY(iStep+1) - vSim[j][iStep+1], 2)*TMath::Power(grPost[j]->GetErrorY(iStep+1), 2);
    }// for j
  }// for iStep
  eRMS_Raw  = sqrt(eRMS_Raw)/(18.0*vRMS_Raw);
  eRMS_Dep  = sqrt(eRMS_Dep)/(18.0*vRMS_Dep);
  eRMS_Post = sqrt(eRMS_Post)/(18.0*vRMS_Post);

  for(int iStep=0;iStep<nStep;iStep++){
    nCounts_Raw=0;
    nCounts_Post=0;    
    string filename = Form("../savefiles/H2-2/H2-2_%dstep.txt", iStep+1);
    ifs.open(filename.c_str());
    //while(ifs>>N_L0>>N_L1>>N_L2>>N_Lfix>>N_R0>>N_R1>>N_R2>>N_Rfix>>anc>>counts){
    while(ifs>>N_L0>>N_L1>>N_L2>>N_Lfix>>N_R0>>N_R1>>N_R2>>N_Rfix>>sumNi>>sumNo>>anc>>counts){
      vIn[0] = (N_L0/2.0)*(N_L0/2.0 + 1);
      vIn[1] = (N_L1/2.0)*(N_L1/2.0 + 1);
      vIn[2] = (N_L2/2.0)*(N_L2/2.0 + 1);
      vIn[3] = (N_Lfix/2.0)*(N_Lfix/2.0 + 1);
      vIn[4] = (N_Rfix/2.0)*(N_Rfix/2.0 + 1);

      nCounts_Raw+=counts;
      for(int i=0;i<counts;i++){
	Cov01_Raw[iStep] += (vIn[0] - grRaw[0]->GetPointY(iStep+1))*(vIn[1] - grRaw[1]->GetPointY(iStep+1));
	Cov02_Raw[iStep] += (vIn[0] - grRaw[0]->GetPointY(iStep+1))*(vIn[2] - grRaw[2]->GetPointY(iStep+1));
	Cov12_Raw[iStep] += (vIn[1] - grRaw[1]->GetPointY(iStep+1))*(vIn[2] - grRaw[2]->GetPointY(iStep+1));	
	if(anc==0 && N_Rfix==0 && N_Lfix==1 && N_L0==N_R0 && N_L1==N_R1 && N_L2==N_R2 && sumNi==1 && sumNo==2){
	  nCounts_Post ++;
	  Cov01_Post[iStep] += (vIn[0] - grPost[0]->GetPointY(iStep+1))*(vIn[1] - grPost[1]->GetPointY(iStep+1));
	  Cov02_Post[iStep] += (vIn[0] - grPost[0]->GetPointY(iStep+1))*(vIn[2] - grPost[2]->GetPointY(iStep+1));
	  Cov12_Post[iStep] += (vIn[1] - grPost[1]->GetPointY(iStep+1))*(vIn[2] - grPost[2]->GetPointY(iStep+1));	  
	}
      }
    }// while
    ifs.close();    

    Cov01_Raw[iStep] = (Cov01_Raw[iStep]/(nCounts_Raw-1))/nCounts_Raw;
    Cov02_Raw[iStep] = (Cov02_Raw[iStep]/(nCounts_Raw-1))/nCounts_Raw;
    Cov12_Raw[iStep] = (Cov12_Raw[iStep]/(nCounts_Raw-1))/nCounts_Raw;

    Cov01_Post[iStep] = (Cov01_Post[iStep]/(nCounts_Post-1))/nCounts_Post;
    Cov02_Post[iStep] = (Cov02_Post[iStep]/(nCounts_Post-1))/nCounts_Post;
    Cov12_Post[iStep] = (Cov12_Post[iStep]/(nCounts_Post-1))/nCounts_Post;
  }// for iStep
  
  for(int iStep=0;iStep<nStep;iStep++){
    eRMSCov_Raw += (grRaw[0]->GetPointY(iStep+1) - vSim[0][iStep+1])*TMath::Power(grRaw[0]->GetErrorY(iStep+1), 2)*(grRaw[0]->GetPointY(iStep+1) - vSim[0][iStep+1]);
    eRMSCov_Raw += (grRaw[1]->GetPointY(iStep+1) - vSim[1][iStep+1])*TMath::Power(grRaw[1]->GetErrorY(iStep+1), 2)*(grRaw[1]->GetPointY(iStep+1) - vSim[1][iStep+1]);
    eRMSCov_Raw += (grRaw[2]->GetPointY(iStep+1) - vSim[2][iStep+1])*TMath::Power(grRaw[2]->GetErrorY(iStep+1), 2)*(grRaw[2]->GetPointY(iStep+1) - vSim[2][iStep+1]);
    eRMSCov_Raw += 2.0*(grRaw[0]->GetPointY(iStep+1) - vSim[0][iStep+1])*Cov01_Raw[iStep]*(grRaw[1]->GetPointY(iStep+1) - vSim[1][iStep+1]);
    eRMSCov_Raw += 2.0*(grRaw[0]->GetPointY(iStep+1) - vSim[0][iStep+1])*Cov02_Raw[iStep]*(grRaw[2]->GetPointY(iStep+1) - vSim[2][iStep+1]);
    eRMSCov_Raw += 2.0*(grRaw[1]->GetPointY(iStep+1) - vSim[1][iStep+1])*Cov12_Raw[iStep]*(grRaw[2]->GetPointY(iStep+1) - vSim[2][iStep+1]);

    eRMSCov_Post += (grPost[0]->GetPointY(iStep+1) - vSim[0][iStep+1])*TMath::Power(grPost[0]->GetErrorY(iStep+1), 2)*(grPost[0]->GetPointY(iStep+1) - vSim[0][iStep+1]);
    eRMSCov_Post += (grPost[1]->GetPointY(iStep+1) - vSim[1][iStep+1])*TMath::Power(grPost[1]->GetErrorY(iStep+1), 2)*(grPost[1]->GetPointY(iStep+1) - vSim[1][iStep+1]);
    eRMSCov_Post += (grPost[2]->GetPointY(iStep+1) - vSim[2][iStep+1])*TMath::Power(grPost[2]->GetErrorY(iStep+1), 2)*(grPost[2]->GetPointY(iStep+1) - vSim[2][iStep+1]);
    eRMSCov_Post += 2.0*(grPost[0]->GetPointY(iStep+1) - vSim[0][iStep+1])*Cov01_Post[iStep]*(grPost[1]->GetPointY(iStep+1) - vSim[1][iStep+1]);
    eRMSCov_Post += 2.0*(grPost[0]->GetPointY(iStep+1) - vSim[0][iStep+1])*Cov02_Post[iStep]*(grPost[2]->GetPointY(iStep+1) - vSim[2][iStep+1]);
    eRMSCov_Post += 2.0*(grPost[1]->GetPointY(iStep+1) - vSim[1][iStep+1])*Cov12_Post[iStep]*(grPost[2]->GetPointY(iStep+1) - vSim[2][iStep+1]);
  }// for iStep
  eRMSCov_Raw  = sqrt(eRMSCov_Raw)/(18.0*vRMS_Raw);
  eRMSCov_Post = sqrt(eRMSCov_Post)/(18.0*vRMS_Post);

  for(int j=0;j<3;j++){
    cout << "j = " << j << endl;
    delete hFrame; hFrame=NULL;
    hFrame = new TH2D("hFrame", ";Time;Electric Energy Density", 50, -0.05, 7.55, 50, 0.0, 2.0);
    hFrame->GetYaxis()->SetNdivisions(408);
    hFrame->GetXaxis()->SetNdivisions(40408);
    hFrame->Draw();
    grQnx_dep2[j]->SetMarkerStyle(21);
    grQnx_dep2[j]->SetMarkerColor(kBlue);
    grQnx_dep2[j]->SetLineColor(kBlue);    
    tl = new TLegend(0.58-0.35, 0.68, 0.92-0.45, 0.92);
    tl->AddEntry(grSim[j]  , "Noiseless", "l");
    tl->AddEntry(grRaw[j], "Raw", "P");
    tl->AddEntry(grQnx_dep2[j], "EM Depolarizing", "P");
    tl->AddEntry(grPost[j], "EM Post-selection", "P");
    tl->SetBorderSize(0);
    tl->SetTextSize(0.04);

    ttx = new TText(0.85, 0.965, Form("link-%d", j));
    ttx->SetNDC();
    ttx->SetTextSize(0.040);
    ttx->Draw();

    tl->Draw();

    grSim[j]->SetLineWidth(2);
    grSim[j]->Draw("sameEL");
    grRaw[j]->Draw("sameEP");
    grQnx_dep2[j]->Draw("sameEP");
    grPost[j]->Draw("sameEP");
    
    if(fEmulator) txP->Draw();
    if(fUpdateFigure) c0->SaveAs(Form("../PDF/H2-2_Obs_link%d.pdf", j));
    c0->Print(Form("%s", PDFName.c_str()), "pdf");
    delete ttx; ttx=NULL;
    delete tl; tl=NULL;
  }

  for(int j=0;j<3;j++){
    cout << " Link-" << j << endl;
    cout << "--------------------------------------------------------"
	 << "---------------------------------------------------------" << endl;
    cout << "| Time ";
    for(int iStep=0;iStep<nStep+1;iStep++)
      cout << "|" << Form("     %.2lf     ", iStep*1.25);
    cout << "|" << endl;

    cout << "| Raw  ";
    for(int iStep=0;iStep<nStep+1;iStep++)
      cout << "|" << Form(" %.2lf +- %.2lf ", grRaw[j]->GetPointY(iStep), grRaw[j]->GetErrorY(iStep));
    cout << "|" << endl;

    cout << "| Dep. ";
    for(int iStep=0;iStep<nStep+1;iStep++)
      if(iStep==0) cout << "|" << Form("     N/A      ");
      else cout << "|" << Form(" %.2lf +- %.2lf ", grQnx_dep2[j]->GetPointY(iStep-1), grQnx_dep2[j]->GetErrorY(iStep-1));
    cout << "|" <<endl;

    cout << "| Post ";
    for(int iStep=0;iStep<nStep+1;iStep++)
      cout << "|" << Form(" %.2lf +- %.2lf ", grPost[j]->GetPointY(iStep), grPost[j]->GetErrorY(iStep));
    cout << "|" << endl;

    cout << "--------------------------------------------------------"
	 << "---------------------------------------------------------" << endl;
  }// for link-j
  // Figure 7: RMS deviations at fixed time and fixed link.
  // The four series are mixed, raw, depolarizing, and post-selection.
  // Exclude t=0, consistently with RMS_full and Eqs. (34)-(36).
  const int nLink = nSite-1;
  const int nSeries = 4;
  const char *seriesName[nSeries] = {"Fully mixed state", "Raw H2-2 measurement",
                                    "EM Depolarizing", "EM Post-selection"};
  double delta[nSeries][nLink][nStep] = {};
  double sigma[nSeries][nLink][nStep] = {};
  double rmsR[nSeries][nStep] = {}, errR[nSeries][nStep] = {};
  double rmsT[nSeries][nLink] = {}, errT[nSeries][nLink] = {};
  for(int r=0; r<nLink; r++){
    for(int k=0; k<nStep; k++){
      const double ref = vSim[r][k+1];
      delta[0][r][k] = ccc[r]-ref;
      delta[1][r][k] = vRaw[r][k+1]-ref;
      delta[2][r][k] = vQnx_dep2[r][k]-ref;
      delta[3][r][k] = vPost[r][k+1]-ref;
      sigma[1][r][k] = eRaw[r][k+1];
      sigma[2][r][k] = eQnx_dep2[r][k];
      sigma[3][r][k] = ePost[r][k+1];
    }
  }
  for(int m=0; m<nSeries; m++){
    for(int k=0; k<nStep; k++){
      double sum2=0., var=0.;
      for(int r=0; r<nLink; r++){
        const double d=delta[m][r][k], e=sigma[m][r][k];
        sum2 += d*d;
        var += d*d*e*e;
      }
      // Inter-link covariance for raw and post-selected sample means.
      // Depolarizing series: diagonal approximation, as in RMS_full.
      if(m==1 || m==3){
        const double c01 = m==1 ? Cov01_Raw[k] : Cov01_Post[k];
        const double c02 = m==1 ? Cov02_Raw[k] : Cov02_Post[k];
        const double c12 = m==1 ? Cov12_Raw[k] : Cov12_Post[k];
        var += 2.*(delta[m][0][k]*delta[m][1][k]*c01
                  +delta[m][0][k]*delta[m][2][k]*c02
                  +delta[m][1][k]*delta[m][2][k]*c12);
      }
      rmsR[m][k] = sqrt(sum2/nLink);
      errR[m][k] = rmsR[m][k]>0. && var>=0.
        ? sqrt(var)/(nLink*rmsR[m][k]) : (m==0 ? 0. : std::numeric_limits<double>::quiet_NaN());
    }
    for(int r=0; r<nLink; r++){
      double sum2=0., var=0.;
      for(int k=0; k<nStep; k++){
        const double d=delta[m][r][k], e=sigma[m][r][k];
        sum2 += d*d;
        var += d*d*e*e;
      }
      // Independent execution results at different times.
      rmsT[m][r] = sqrt(sum2/nStep);
      errT[m][r] = rmsT[m][r]>0. && var>=0.
        ? sqrt(var)/(nStep*rmsT[m][r]) : (m==0 ? 0. : std::numeric_limits<double>::quiet_NaN());
    }
  }
  cout << "\nFigure 7: r-averaged RMS (fixed time)" << endl;
  for(int k=0; k<nStep; k++){
    cout << Form("t = %.2f", dt*(k+1));
    for(int m=0; m<nSeries; m++)
      cout << " | " << seriesName[m] << Form(": %.6f +- %.6f", rmsR[m][k], errR[m][k]);
    cout << endl;
  }
  cout << "\nFigure 7: t-averaged RMS (fixed link)" << endl;
  for(int r=0; r<nLink; r++){
    cout << "r = " << r;
    for(int m=0; m<nSeries; m++)
      cout << " | " << seriesName[m] << Form(": %.6f +- %.6f", rmsT[m][r], errT[m][r]);
    cout << endl;
  }
  // Check that both marginal RMS series recover the consolidated RMS.
  for(int m=0; m<nSeries; m++){
    double sr=0., st=0.;
    for(int k=0; k<nStep; k++) sr += rmsR[m][k]*rmsR[m][k];
    for(int r=0; r<nLink; r++) st += rmsT[m][r]*rmsT[m][r];
    cout << seriesName[m] << Form(": RMS_full from r-average = %.6f, from t-average = %.6f",
                                  sqrt(sr/nStep), sqrt(st/nLink)) << endl;
  }

  // Figure 7 contains central values only (no error bars).
  // Statistical uncertainties are printed above and stored in the graphs.
  const int rmsColors[nSeries] = {kBlack, kBlack, kBlue, kRed};
  const int rmsMarkers[nSeries] = {1, 20, 21, 22};
  for(int panel=0; panel<2; panel++){
    c0->Clear();
    c0->SetLogy(1);
    //c0->SetGrid();
    const int nPoints = panel==0 ? nStep : nLink;
    const char *title = panel==0 ? ";Evolution time, t;r-averaged RMS #Delta H_{E}(r,t)"
                                 : ";Link position, r;t-averaged RMS #Delta H_{E}(r,t)";
    TH2D *frame = new TH2D(Form("hRMS_%d", panel), title, 50,
                          panel==0 ? 0. : -0.5,
                          panel==0 ? dt*(nStep+1) : nLink-0.5,
                          50, 0.01, 1.5);
    frame->SetDirectory(nullptr);
    frame->GetXaxis()->SetNdivisions(panel==0 ? 506 : 3);
    frame->Draw();
    TGraphErrors *graphs[nSeries];
    TLegend *legend = panel==0 ? new TLegend(0.20,0.20,0.20+0.4,0.20+0.18)
                                : new TLegend(0.20,0.72,0.20+0.4,0.72+0.18);
    legend->SetBorderSize(0);
    legend->SetTextSize(0.032);
    for(int m=0; m<nSeries; m++){
      graphs[m] = new TGraphErrors(nPoints);
      graphs[m]->SetLineColor(rmsColors[m]);
      graphs[m]->SetMarkerColor(rmsColors[m]);
      graphs[m]->SetMarkerStyle(rmsMarkers[m]);
      graphs[m]->SetLineStyle(m==0 ? 2 : 1);
      for(int k=0; k<nPoints; k++){
        graphs[m]->SetPoint(k, panel==0 ? dt*(k+1) : double(k),
                            panel==0 ? rmsR[m][k] : rmsT[m][k]);
        graphs[m]->SetPointError(k, 0., panel==0 ? errR[m][k] : errT[m][k]);
      }
      graphs[m]->Draw(m==0 ? "L SAME" : "LPX SAME");
      legend->AddEntry(graphs[m], seriesName[m], m==0 ? "l" : "lp");
    }
    legend->Draw();
    if(fUpdateFigure) c0->SaveAs(panel==0 ? "../PDF/H2-2_RMS_r_averaged.pdf"
                                          : "../PDF/H2-2_RMS_t_averaged.pdf");
    c0->Print(PDFName.c_str(), "pdf");
    c0->Clear();
    delete legend;
    for(int m=0; m<nSeries; m++) delete graphs[m];
    delete frame;
    c0->SetLogy(0);
  }

  c0->Print(Form("%s]", PDFName.c_str()), "pdf");

  cout << "RMS_full (Raw)  = " << Form("%.3lf", vRMS_Raw)  << " +- " << Form("%.3lf", eRMS_Raw) << Form(" (Cov. %.3lf)", eRMSCov_Raw) << endl;
  cout << "RMS_full (Dep)  = " << Form("%.3lf", vRMS_Dep)  << " +- " << Form("%.3lf", eRMS_Dep) << endl;
  cout << "RMS_full (Post) = " << Form("%.3lf", vRMS_Post) << " +- " << Form("%.3lf", eRMS_Post) << Form(" (Cov. %.3lf)", eRMSCov_Post) << endl;
  
  return 0;
}

int InitSetup(void){
  gStyle->SetOptTitle(0);
  gStyle->SetOptStat(0);
  gStyle->SetOptFit(0);
  gStyle->SetPadTickX(1);
  gStyle->SetPadTickY(1);

  gStyle->SetPaperSize(20,26);
  // set margin sizes
  gStyle->SetPadTopMargin(0.05);
  gStyle->SetPadBottomMargin(0.16);
  gStyle->SetPadRightMargin(0.05);
  gStyle->SetPadLeftMargin(0.16);

  // set title offsets (for axis label)
  gStyle->SetTitleXOffset(1.4);
  gStyle->SetTitleYOffset(1.4);

  Double_t tsize=0.05;
  Int_t font=42; // Helvetica
  gStyle->SetTextFont(font);

  gStyle->SetTextSize(tsize);
  gStyle->SetLabelFont(font,"x");
  gStyle->SetTitleFont(font,"x");
  gStyle->SetLabelFont(font,"y");
  gStyle->SetTitleFont(font,"y");
  gStyle->SetLabelFont(font,"z");
  gStyle->SetTitleFont(font,"z");
  
  gStyle->SetLabelSize(tsize,"x");
  gStyle->SetTitleSize(tsize,"x");
  gStyle->SetLabelSize(tsize,"y");
  gStyle->SetTitleSize(tsize,"y");
  gStyle->SetLabelSize(tsize,"z");
  gStyle->SetTitleSize(tsize,"z");

  // use bold lines and markers
  gStyle->SetMarkerStyle(20);
  gStyle->SetMarkerSize(1.2);
  gStyle->SetHistLineWidth(2.);
  gStyle->SetLineStyleString(2,"[12 12]"); // postscript dashes

  gStyle->SetErrorX(0.0001);
  gStyle->SetEndErrorSize(0.);

  txP = new TText(0.18, 0.965, "Emulator results");
  txP->SetNDC();
  txP->SetTextSize(0.040);
  txP->SetTextColor(kRed);

  c0 = new TCanvas("c0", "c0", 800, 600);
  hAll  = new TH1D("hAll", "", nStep+1, -0.5, nStep+0.5);
  hPass = new TH1D("hPass", "", nStep+1, -0.5, nStep+0.5);
  f1 = new TF1("f1", "[0]*x", -0.5, 6.5);
  f1->SetNpx(1000);

  grRemain = new TGraph();
  for(int i=0;i<nObs;i++){
    hSim[i] = new TH1D(Form("hSim_%d", i), "", 1000, 0, 10);
    hRaw[i] = new TH1D(Form("hRaw_%d", i), "", 1000, 0, 10);
    hPost[i] = new TH1D(Form("hPost_%d", i), "", 1000, 0, 10);

    grSim[i] = new TGraphErrors();
    grRaw[i] = new TGraphErrors();
    grPost[i] = new TGraphErrors();

    grPdep1[i] = new TGraphErrors();
    grPdep1[i]->SetMarkerStyle(8);
    if(i!=4){
      grPdep1[i]->SetLineColor(MyCol[i]);
      grPdep1[i]->SetMarkerColor(MyCol[i]);
    }else{
      grPdep1[i]->SetLineColor(kBlack);
      grPdep1[i]->SetMarkerColor(kBlack);
    }

    grPdep2[i] = new TGraphErrors(); 
    //grPdep2[i]->SetMarkerStyle(8);
    grPdep2[i]->SetMarkerStyle(21+i);
   if(i!=4){
      grPdep2[i]->SetLineColor(MyCol[i]);
      grPdep2[i]->SetMarkerColor(MyCol[i]);
    }else{
      grPdep2[i]->SetLineColor(kBlack);
      grPdep2[i]->SetMarkerColor(kBlack);
    }

    grPdep3[i] = new TGraphErrors();
    //grPdep3[i]->SetMarkerStyle(8);
    grPdep3[i]->SetMarkerStyle(21+i);
    if(i!=4){
      grPdep3[i]->SetLineColor(MyCol[i]);
      grPdep3[i]->SetMarkerColor(MyCol[i]);
    }else{
      grPdep3[i]->SetLineColor(kBlack);
      grPdep3[i]->SetMarkerColor(kBlack);
    }
    
    
    grSim[i]->SetLineColor(kBlack);
    grSim[i]->SetLineStyle(2);
    grRaw[i]->SetLineColor(kBlack);
    grPost[i]->SetLineColor(kRed);
    grRaw[i]->SetMarkerColor(kBlack);
    grPost[i]->SetMarkerColor(kRed);
    grRaw[i]->SetMarkerStyle(20);
    grPost[i]->SetMarkerStyle(22);

    grQnx_dep1[i] = new TGraphErrors();
    grQnx_dep1[i]->SetMarkerStyle(8);
    grQnx_dep1[i]->SetMarkerColor(kBlue);
    grQnx_dep1[i]->SetLineColor(kBlue);

    grQnx_dep2[i] = new TGraphErrors();
    grQnx_dep2[i]->SetMarkerStyle(22);
    grQnx_dep2[i]->SetMarkerColor(MyCol[1]);
    grQnx_dep2[i]->SetLineColor(MyCol[1]);

    grQnx_dep2_fit[i] = new TGraphErrors();
    grQnx_dep2_fit[i]->SetMarkerStyle(21);
    grQnx_dep2_fit[i]->SetMarkerColor(MyCol[1]);
    grQnx_dep2_fit[i]->SetLineColor(MyCol[1]);

    grQnx_dep3[i] = new TGraphErrors();
    grQnx_dep3[i]->SetMarkerStyle(22);
    grQnx_dep3[i]->SetMarkerColor(MyCol[2]);
    grQnx_dep3[i]->SetLineColor(MyCol[2]);

    grQnx_dep3_fit[i] = new TGraphErrors();
    grQnx_dep3_fit[i]->SetMarkerStyle(21);
    grQnx_dep3_fit[i]->SetMarkerColor(MyCol[2]);
    grQnx_dep3_fit[i]->SetLineColor(MyCol[2]);

  }

  for(int iObs=0;iObs<nObs;iObs++){
    for(int iStep=0;iStep<nStep+1;iStep++){
      grSim[iObs]->SetPoint(iStep, dt*iStep, vSim[iObs][iStep]);
    }// for iStep
  }// for iObs

  return 0;
}

int LoadMainResults(void){
  hPass->Reset();
  hAll->Reset();
  for(int iStep=0;iStep<nStep+1;iStep++){
    for(int j=0;j<nObs;j++){
      hRaw[j]->Reset();
      hPost[j]->Reset();
    }

    string filename = Form("../savefiles/H2-2/H2-2_%dstep.txt", iStep);
    ifs.open(filename.c_str());
    cout << "Load File: " << filename << endl;
    
    while(ifs>>N_L0>>N_L1>>N_L2>>N_Lfix>>N_R0>>N_R1>>N_R2>>N_Rfix>>sumNi>>sumNo>>anc>>counts){
      vIn[0] = (N_L0/2.0)*(N_L0/2.0 + 1);
      vIn[1] = (N_L1/2.0)*(N_L1/2.0 + 1);
      vIn[2] = (N_L2/2.0)*(N_L2/2.0 + 1);
      vIn[3] = (N_Lfix/2.0)*(N_Lfix/2.0 + 1);
      vIn[4] = (N_Rfix/2.0)*(N_Rfix/2.0 + 1);
      
      for(int j=0;j<nObs;j++){
	for(int i=0;i<counts;i++){	  
	  hRaw[j]->Fill(vIn[j]);
	  if(j==0)
	    hAll->Fill(iStep);
	  
	  if(anc==0 && N_Rfix==0 && N_Lfix==1 && N_L0==N_R0 && N_L1==N_R1 && N_L2==N_R2 && sumNi==1 && sumNo==2){
	    hPost[j]->Fill(vIn[j]);
	  }else{
	    if(j==0)
	      hPass->Fill(iStep);
	  }
	} // for counts
      }// for j
    }// while
    ifs.close();
    
    for(int j=0;j<nObs;j++){
      vRaw[j][iStep] = hRaw[j]->GetMean();
      eRaw[j][iStep] = hRaw[j]->GetMeanError();
      grRaw[j]->SetPoint(iStep, dt*iStep, vRaw[j][iStep]);
      grRaw[j]->SetPointError(iStep, 0.0, eRaw[j][iStep]);

      vPost[j][iStep] = hPost[j]->GetMean();
      ePost[j][iStep] = hPost[j]->GetMeanError();
      grPost[j]->SetPoint(iStep, dt*iStep, vPost[j][iStep]);
      grPost[j]->SetPointError(iStep, 0.0, ePost[j][iStep]);
    }
    
    vDiscard[iStep] = 1.0 - hPost[0]->GetEntries()/hRaw[0]->GetEntries();
    grRemain->SetPoint(iStep, iStep, hPost[0]->GetEntries());
  }// for iStep
  grDiscard = new TGraphAsymmErrors(hPass, hAll);

  hPass->Reset();
  hAll->Reset();

  return 0;
}


int LoadZeroInit(void){
  for(int iStep=0;iStep<nStep;iStep++){
    for(int j=0;j<nObs;j++){
      hRaw[j]->Reset();
    }

    string filename = Form("../savefiles/H2-2_zeroinit/H2-2_zeroinit_%dstep.txt", iStep+1);
    ifs.open(filename.c_str());
    cout << "Load File: " << filename << endl;
    
    while(ifs>>N_L0>>N_L1>>N_L2>>N_Lfix>>N_R0>>N_R1>>N_R2>>N_Rfix>>sumNi>>sumNo>>anc>>counts){
      vIn[0] = (N_L0/2.0)*(N_L0/2.0 + 1);
      vIn[1] = (N_L1/2.0)*(N_L1/2.0 + 1);
      vIn[2] = (N_L2/2.0)*(N_L2/2.0 + 1);
      vIn[3] = (N_Lfix/2.0)*(N_Lfix/2.0 + 1);
      vIn[4] = (N_Rfix/2.0)*(N_Rfix/2.0 + 1);
      
      for(int j=0;j<nObs;j++){
	for(int i=0;i<counts;i++){	  
	  hRaw[j]->Fill(vIn[j]);
	} // for counts
      }// for j
    }// while
    ifs.close();
  
    for(int j=0;j<nObs;j++){
      vRaw[j][iStep] = hRaw[j]->GetMean();
      eRaw[j][iStep] = hRaw[j]->GetMeanError();

      vPdep2[j][iStep]= 1.0 - (vRaw[j][iStep] - ccc[j])/(0.0 - ccc[j]);
      ePdep2[j][iStep]= TMath::Abs(eRaw[j][iStep]/(0.0 - ccc[j]));
    }
    for(int j=0;j<nObs;j++){
      double vObs = vRaw[j][iStep];
      double eObs = eRaw[j][iStep];
      double vP = vPdep2[j][iStep];
      double eP = ePdep2[j][iStep];
      //cout << "iStep = " << iStep+1 << ", j = " << j << ", vObs =  " << vObs << endl;

      grPdep2[j]->SetPoint(iStep, iStep+1, vPdep2[j][iStep]);
      grPdep2[j]->SetPointError(iStep, 0.0, ePdep2[j][iStep]);
    }
  }// for iStep

  return 0;
}

int LoadSimResults(void){
  ifstream fin("../savefiles/NoiselessTrotter.txt");

  if(!fin.is_open()){
    cerr << "ERROR: Cannot open NoiselessTrotter.txt" << endl;
    return -1;
  }

  for(int j=0;j<nObs;j++){
    for(int iStep=0;iStep<nStep+1;iStep++){
      if(!(fin >> vSim[j][iStep])){
        cerr << "ERROR: Invalid simulation data" << endl;
        return -1;
      }
    }
  }

  fin.close();

  return 0;
}
