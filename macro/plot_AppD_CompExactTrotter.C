{
  // ============================================================
  // Input files
  // ============================================================
  const char* file_ode = "../savefiles/ExactCalculation.txt";
  const char* file_sim = "../savefiles/NoiselessTrotter.txt";

  // ============================================================
  // Read ODE data: 1001 rows x 4 columns
  // t, expval0, expval1, expval2
  // ============================================================
  std::vector<double> t_ode;
  std::vector<double> y_ode[3];

  {
    std::ifstream fin(file_ode);

    if (!fin.is_open()) {
      std::cerr << "Cannot open " << file_ode << std::endl;
      return;
    }

    std::string line;

    while (std::getline(fin, line)) {

      // Skip header / comment lines
      if (line.empty() || line[0] == '#')
	continue;

      std::stringstream ss(line);

      double t, y0, y1, y2;

      if (ss >> t >> y0 >> y1 >> y2) {
	t_ode.push_back(t);
	y_ode[0].push_back(y0);
	y_ode[1].push_back(y1);
	y_ode[2].push_back(y2);
      }
    }
  }

  // ============================================================
  // Read simulation data: 5 rows x 7 columns
  // Rows: observables; columns: Trotter steps 0 through 6
  // Only the first three rows (links 0, 1, 2) are plotted.
  // ============================================================
  const int nObs = 5;
  const int nStep = 6;
  const double dt = 1.25;
  std::vector<double> t_sim;
  std::vector<double> y_sim[3];

  {
    std::ifstream fin(file_sim);
    if (!fin.is_open()) {
      std::cerr << "Cannot open " << file_sim << std::endl;
      return;
    }

    double vSim[nObs][nStep+1] = {};
    for (int j = 0; j < nObs; ++j) {
      for (int k = 0; k <= nStep; ++k) {
        if (!(fin >> vSim[j][k]) || !std::isfinite(vSim[j][k])) {
          std::cerr << "Invalid simulation data: " << file_sim
                    << " (row " << j+1 << ", column " << k+1 << ")" << std::endl;
          return;
        }
      }
    }
    fin >> std::ws;
    if (!fin.eof()) {
      std::cerr << "Unexpected extra data in " << file_sim << std::endl;
      return;
    }

    for (int k = 0; k <= nStep; ++k) {
      t_sim.push_back(k * dt);
      for (int j = 0; j < 3; ++j)
        y_sim[j].push_back(vSim[j][k]);
    }
  }

  std::cout << "ODE points: " << t_ode.size() << std::endl;
  std::cout << "Sim points: " << t_sim.size() << std::endl;

  // ============================================================
  // Colors
  // ============================================================
  const int colors[3] = {
    EColor::kRed,
    EColor::kOrange,
    EColor::kGreen + 1
  };

  // ============================================================
  // TGraphs
  // ============================================================
  TGraph* gr_ode[3];
  TGraph* gr_sim[3];

  for (int i = 0; i < 3; ++i) {

    gr_ode[i] = new TGraph(
			   t_ode.size(),
			   t_ode.data(),
			   y_ode[i].data()
			   );

    gr_sim[i] = new TGraph(
			   t_sim.size(),
			   t_sim.data(),
			   y_sim[i].data()
			   );

    // ODE: solid line
    gr_ode[i]->SetLineColor(colors[i]);
    gr_ode[i]->SetLineStyle(1);
    gr_ode[i]->SetLineWidth(2);

    // Sim: dashed line
    gr_sim[i]->SetLineColor(colors[i]);
    gr_sim[i]->SetLineStyle(2);
    gr_sim[i]->SetLineWidth(2);
  }

  // ============================================================
  // Canvas
  // ============================================================
  TCanvas* c1 = new TCanvas(
			    "c1",
			    "Expectation values",
			    800,
			    600
			    );

  c1->SetLeftMargin(0.13);
  c1->SetRightMargin(0.05);
  c1->SetBottomMargin(0.12);
  c1->SetTopMargin(0.07);

  // ============================================================
  // Empty TH2D for frame / axis control
  //
  // Adjust xmin, xmax, ymin, ymax as needed
  // ============================================================
  double xmin = 0.0;
  double xmax = 7.5;
  double ymin = 0.0;
  double ymax = 2.05;

  TH2D* frame = new TH2D(
			 "frame",
			 "",
			 100,
			 xmin,
			 xmax,
			 100,
			 ymin,
			 ymax
			 );

  frame->SetStats(0);

  frame->GetXaxis()->SetTitle("Time");
  frame->GetYaxis()->SetTitle("Electric Energy Density");

  frame->GetXaxis()->SetTitleSize(0.05);
  frame->GetYaxis()->SetTitleSize(0.05);
  frame->GetYaxis()->SetNdivisions(405);

  frame->GetXaxis()->SetLabelSize(0.055);
  frame->GetYaxis()->SetLabelSize(0.055);

  frame->GetXaxis()->SetTitleOffset(1.0);
  frame->GetYaxis()->SetTitleOffset(1.2);

  frame->Draw();

  // ============================================================
  // Draw graphs
  // ============================================================
  for (int i = 0; i < 3; ++i) {
    gr_ode[i]->Draw("L SAME");
    gr_sim[i]->Draw("L SAME");
  }

  // ============================================================
  // Legend
  // 2 columns x 3 rows
  // ============================================================
  double x_label   = 0.60+0.1;
  double x_exact1  = 0.65+0.08;
  double x_exact2  = 0.72+0.08;
  double x_trot1   = 0.78+0.05;
  double x_trot2   = 0.85+0.05;

  double y_header = 0.86;
  double y0       = 0.80;
  double dy       = 0.055;

  // ------------------------------------------------------------
  // Text
  // ------------------------------------------------------------
  TLatex latex;
  latex.SetNDC();
  latex.SetTextSize(0.045);

  // Headers
  latex.SetTextAlign(22);
  latex.DrawLatex(
		  0.5 * (x_exact1 + x_exact2),
		  y_header,
		  "Exact"
		  );

  latex.DrawLatex(
		  0.5 * (x_trot1 + x_trot2),
		  y_header,
		  "Trotter"
		  );

  // Row labels
  latex.SetTextAlign(32);

  latex.DrawLatex(x_label, y0,        "Link 0");
  latex.DrawLatex(x_label, y0 - dy,   "Link 1");
  latex.DrawLatex(x_label, y0 - 2*dy, "Link 2");


  for (int i = 0; i < 3; ++i) {

    double y = y0 - i * dy;

    // Exact: solid
    TLine* lineExact = new TLine(
				 x_exact1,
				 y,
				 x_exact2,
				 y
				 );

    lineExact->SetNDC();
    lineExact->SetLineColor(colors[i]);
    lineExact->SetLineStyle(1);
    lineExact->SetLineWidth(2);
    lineExact->Draw();

    // Trotter: dashed
    TLine* lineTrotter = new TLine(
				   x_trot1,
				   y,
				   x_trot2,
				   y
				   );

    lineTrotter->SetNDC();
    lineTrotter->SetLineColor(colors[i]);
    lineTrotter->SetLineStyle(2);
    lineTrotter->SetLineWidth(2);
    lineTrotter->Draw();
  }
    
  c1->RedrawAxis();
  c1->SaveAs("../PDF/CompExactTrotter.pdf", "pdf");
}
