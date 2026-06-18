// PostFit3DShapesFromWorkspace.cpp
//
// 3D analogue of CombineHarvester's PostFit2DShapesFromWorkspace.cpp.
// Saves pre-/post-fit shapes for every channel/process as TH3F, organized as
//   <bin>_prefit/<process>      <bin>_postfit/<process>
//   prefit/<process>            postfit/<process>        (with --total-shapes)
// plus TotalBkg / TotalSig / TotalProcs / data_obs, exactly like the 2D tool.
//
// REVIEWED DRAFT: depends on the 3D CombineHarvester library methods in
// CombineHarvester_3D_methods.cc (Get3DShape*, GetObserved3DShape,
// RestoreBinning3D, Process::ShapeAsTH3F, observable_z). Compile after merging
// those and adding this file to CombineTools/BuildFile.xml.
//
// Differences vs the 2D tool: TH2F->TH3F, Get2D*->Get3D*, RestoreBinning2D->
// RestoreBinning3D. The yield covariance/correlation matrices remain TH2F
// (they are bin-index x bin-index, independent of observable dimensionality).
// --reverse-bins is dropped (ambiguous in 3D); unroll at plot time instead.

#include <map>
#include "boost/program_options.hpp"
#include "boost/format.hpp"
#include "TSystem.h"
#include "TH2F.h"
#include "TH3F.h"
#include "CombineHarvester/CombineTools/interface/CombineHarvester.h"
#include "CombineHarvester/CombineTools/interface/ParseCombineWorkspace.h"
#include "CombineHarvester/CombineTools/interface/TFileIO.h"
#include "CombineHarvester/CombineTools/interface/Logging.h"

namespace po = boost::program_options;
using namespace std;

int main(int argc, char* argv[]) {
  gSystem->Load("libHiggsAnalysisCombinedLimit");

  string datacard, workspace, fitresult, mass, output, data = "data_obs", freeze_arg;
  bool postfit = false, no_sampling = false, factors = false, covariance = false;
  bool skip_prefit = false, skip_proc_errs = false, total_shapes = false;
  unsigned samples = 500;

  po::options_description config("Configuration");
  config.add_options()
    ("workspace,w", po::value<string>(&workspace)->required(), "Input workspace file [REQUIRED]")
    ("dataset",     po::value<string>(&data)->default_value(data), "Input dataset name")
    ("datacard,d",  po::value<string>(&datacard), "Input datacard, only used for rebinning")
    ("output,o",    po::value<string>(&output)->required(), "Output root file [REQUIRED]")
    ("fitresult,f", po::value<string>(&fitresult)->default_value(fitresult), "RooFitResult file:name (postfit)")
    ("mass,m",      po::value<string>(&mass)->default_value(""), "Signal mass point")
    ("postfit",     po::value<bool>(&postfit)->default_value(postfit)->implicit_value(true), "Also make post-fit histograms")
    ("no-sampling", po::value<bool>(&no_sampling)->default_value(no_sampling)->implicit_value(true), "Disable cov-matrix sampling for post-fit uncertainty")
    ("samples",     po::value<unsigned>(&samples)->default_value(samples), "Number of samples for the uncertainty")
    ("print",       po::value<bool>(&factors)->default_value(factors)->implicit_value(true), "Print bkg uncert/scale-factor tables")
    ("freeze",      po::value<string>(&freeze_arg)->default_value(freeze_arg), "PARAM1,PARAM2=X,...")
    ("covariance",  po::value<bool>(&covariance)->default_value(covariance)->implicit_value(true), "Save yield covariance/correlation (TH2F)")
    ("skip-prefit", po::value<bool>(&skip_prefit)->default_value(skip_prefit)->implicit_value(true), "Skip the pre-fit evaluation")
    ("skip-proc-errs", po::value<bool>(&skip_proc_errs)->default_value(skip_proc_errs)->implicit_value(true), "Skip per-process errors")
    ("total-shapes", po::value<bool>(&total_shapes)->default_value(total_shapes)->implicit_value(true), "Also save shapes summed over all channels");

  po::variables_map vm;
  po::store(po::command_line_parser(argc, argv).options(config).run(), vm);
  po::notify(vm);

  TFile infile(workspace.c_str());
  RooWorkspace *ws = dynamic_cast<RooWorkspace*>(gDirectory->Get("w"));
  if (!ws) throw std::runtime_error(FNERROR("Could not locate workspace in input file"));

  ch::CombineHarvester cmb;
  cmb.SetFlag("workspaces-use-clone", true);
  ch::ParseCombineWorkspace(cmb, *ws, "ModelConfig", data, false);

  if (!freeze_arg.empty()) {
    vector<string> freeze_vec;
    boost::split(freeze_vec, freeze_arg, boost::is_any_of(","));
    for (auto const& item : freeze_vec) {
      vector<string> parts; boost::split(parts, item, boost::is_any_of("="));
      ch::Parameter *par = cmb.GetParameter(parts[0]);
      if (!par) throw std::runtime_error(FNERROR("Requested variable to freeze does not exist"));
      if (parts.size() == 2) par->set_val(boost::lexical_cast<double>(parts[1]));
      par->set_frozen(true);
    }
  }

  ch::CombineHarvester cmb_card;
  cmb_card.SetFlag("workspaces-use-clone", true);
  if (datacard != "") cmb_card.ParseDatacard(datacard, "", "", "", 0, mass);

  cmb.FilterProcs([&](ch::Process * proc) {
    return !proc->shape() && !proc->data() && !proc->pdf();
  });

  auto bins = cmb.cp().bin_set();

  TFile outfile(output.c_str(), "RECREATE");
  TH1::AddDirectory(false);

  map<string, map<string, TH3F>> pre_shapes;
  map<string, TH3F> pre_shapes_tot;

  if (!skip_prefit) {
    if (total_shapes) {
      pre_shapes_tot["data_obs"]   = cmb.GetObserved3DShape();
      pre_shapes_tot["TotalBkg"]   = cmb.cp().backgrounds().Get3DShapeWithUncertainty();
      pre_shapes_tot["TotalSig"]   = cmb.cp().signals().Get3DShapeWithUncertainty();
      pre_shapes_tot["TotalProcs"] = cmb.cp().Get3DShapeWithUncertainty();
      if (datacard != "") {
        TH3F ref = cmb_card.cp().GetObserved3DShape();
        for (auto & it : pre_shapes_tot) it.second = ch::RestoreBinning3D(it.second, ref);
      }
      outfile.cd();
      for (auto& it : pre_shapes_tot) ch::WriteToTFile(&(it.second), &outfile, "prefit/" + it.first);
    }
    for (auto bin : bins) {
      ch::CombineHarvester cmb_bin = cmb.cp().bin({bin});
      pre_shapes[bin]["data_obs"] = cmb_bin.GetObserved3DShape();
      for (auto proc : cmb_bin.process_set()) {
        std::cout << ">> prefit: " << bin << "," << proc << std::endl;
        pre_shapes[bin][proc] = skip_proc_errs
            ? cmb_bin.cp().process({proc}).Get3DShape()
            : cmb_bin.cp().process({proc}).Get3DShapeWithUncertainty();
      }
      pre_shapes[bin]["TotalBkg"]   = cmb_bin.cp().backgrounds().Get3DShapeWithUncertainty();
      pre_shapes[bin]["TotalSig"]   = cmb_bin.cp().signals().Get3DShapeWithUncertainty();
      pre_shapes[bin]["TotalProcs"] = cmb_bin.cp().Get3DShapeWithUncertainty();
      if (datacard != "") {
        TH3F ref = cmb_card.cp().bin({bin}).GetObserved3DShape();
        for (auto & it : pre_shapes[bin]) it.second = ch::RestoreBinning3D(it.second, ref);
      }
      outfile.cd();
      for (auto& it : pre_shapes[bin]) ch::WriteToTFile(&(it.second), &outfile, bin + "_prefit/" + it.first);
    }
  }

  if (postfit) {
    RooFitResult res = ch::OpenFromTFile<RooFitResult>(fitresult);
    cmb.UpdateParameters(res);

    map<string, map<string, TH3F>> post_shapes;
    map<string, TH2F> post_yield_cov, post_yield_cor;   // bin-index x bin-index -> stay TH2F
    map<string, TH3F> post_shapes_tot;

    if (total_shapes) {
      post_shapes_tot["data_obs"]   = cmb.GetObserved3DShape();
      auto b = cmb.cp().backgrounds(); auto s = cmb.cp().signals();
      post_shapes_tot["TotalBkg"]   = no_sampling ? b.Get3DShapeWithUncertainty() : b.Get3DShapeWithUncertainty(res, samples);
      post_shapes_tot["TotalSig"]   = no_sampling ? s.Get3DShapeWithUncertainty() : s.Get3DShapeWithUncertainty(res, samples);
      post_shapes_tot["TotalProcs"] = no_sampling ? cmb.cp().Get3DShapeWithUncertainty() : cmb.cp().Get3DShapeWithUncertainty(res, samples);
      if (datacard != "") {
        TH3F ref = cmb_card.cp().GetObserved3DShape();
        for (auto & it : post_shapes_tot) it.second = ch::RestoreBinning3D(it.second, ref);
      }
      outfile.cd();
      for (auto & it : post_shapes_tot) ch::WriteToTFile(&(it.second), &outfile, "postfit/" + it.first);
    }

    for (auto bin : bins) {
      ch::CombineHarvester cmb_bin = cmb.cp().bin({bin});
      post_shapes[bin]["data_obs"] = cmb_bin.GetObserved3DShape();
      for (auto proc : cmb_bin.process_set()) {
        auto cmb_proc = cmb_bin.cp().process({proc});
        std::cout << ">> postfit: " << bin << "," << proc << std::endl;
        post_shapes[bin][proc] = skip_proc_errs
            ? cmb_proc.Get3DShape()
            : (no_sampling ? cmb_proc.Get3DShapeWithUncertainty() : cmb_proc.Get3DShapeWithUncertainty(res, samples));
      }
      if (!no_sampling && covariance) {
        post_yield_cov[bin] = cmb_bin.GetRateCovariance(res, samples);
        post_yield_cor[bin] = cmb_bin.GetRateCorrelation(res, samples);
      }
      auto b = cmb_bin.cp().backgrounds(); auto s = cmb_bin.cp().signals();
      post_shapes[bin]["TotalBkg"]   = no_sampling ? b.Get3DShapeWithUncertainty() : b.Get3DShapeWithUncertainty(res, samples);
      post_shapes[bin]["TotalSig"]   = no_sampling ? s.Get3DShapeWithUncertainty() : s.Get3DShapeWithUncertainty(res, samples);
      post_shapes[bin]["TotalProcs"] = no_sampling ? cmb_bin.cp().Get3DShapeWithUncertainty() : cmb_bin.cp().Get3DShapeWithUncertainty(res, samples);
      if (datacard != "") {
        TH3F ref = cmb_card.cp().bin({bin}).GetObserved3DShape();
        for (auto & it : post_shapes[bin]) it.second = ch::RestoreBinning3D(it.second, ref);
      }
      outfile.cd();
      for (auto & it : post_shapes[bin]) ch::WriteToTFile(&(it.second), &outfile, bin + "_postfit/" + it.first);
      for (auto & it : post_yield_cov) ch::WriteToTFile(&(it.second), &outfile, it.first + "_cov");
      for (auto & it : post_yield_cor) ch::WriteToTFile(&(it.second), &outfile, it.first + "_cor");
    }
  }

  outfile.Close();
  return 0;
}