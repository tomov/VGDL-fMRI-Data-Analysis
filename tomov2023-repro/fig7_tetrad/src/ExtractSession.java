import java.io.*;
import java.util.*;
import edu.cmu.tetrad.data.*;
import edu.cmu.tetrad.graph.*;
import edu.cmu.tetrad.session.*;
import edu.cmu.tetrad.util.Parameters;
import edu.cmu.tetradapp.model.*;

/**
 * Deserializes a Tetrad 6.9.0 GUI session (.tet) headlessly and dumps, per session box:
 * model class, parents, datasets (name, dims, variables, fingerprint), algorithm + parameters,
 * and result graphs (edge lists). Usage: ExtractSession <file.tet> <outdir> [dumpData]
 */
public class ExtractSession {
    public static void main(String[] args) throws Exception {
        File in = new File(args[0]);
        File out = new File(args[1]);
        boolean dumpData = args.length > 2 && args[2].equals("dumpData");
        out.mkdirs();
        ObjectInputStream ois = new ObjectInputStream(new BufferedInputStream(new FileInputStream(in)));
        Object meta = ois.readObject();
        Object o = ois.readObject();
        ois.close();
        PrintWriter rep = new PrintWriter(new FileWriter(new File(out, "session_dump.txt")));
        if (meta instanceof TetradMetadata) {
            rep.println("TetradMetadata version=" + ((TetradMetadata) meta).getVersion() + " date=" + ((TetradMetadata) meta).getDate());
        }
        SessionWrapper sw = (SessionWrapper) o;
        rep.println("Session: " + sw.getName());
        for (Node n : sw.getNodes()) {
            SessionNodeWrapper w = (SessionNodeWrapper) n;
            SessionNode sn = w.getSessionNode();
            rep.println("\n=== BOX '" + sn.getDisplayName() + "' (name=" + sn.getName() + ", type=" + w.getButtonType() + ", xy=" + w.getCenterX() + "," + w.getCenterY() + ")");
            List<String> pn = new ArrayList<>();
            for (SessionNode p : sn.getParents()) pn.add(p.getDisplayName());
            Collections.sort(pn);
            rep.println("parents: " + pn);
            Object m = sn.getModel();
            rep.println("model: " + (m == null ? "null" : m.getClass().getName()));
            if (m == null) continue;
            String tag = (sn.getDisplayName().replace("!", "X") + (pn.isEmpty() ? "" : "__from_" + String.join("+", pn))).replaceAll("[^A-Za-z0-9_.+-]", "_");
            if (m instanceof DataWrapper) {
                DataModelList dml = ((DataWrapper) m).getDataModelList();
                rep.println("n datasets: " + dml.size());
                int k = 0;
                for (DataModel dm : dml) {
                    k++;
                    if (dm instanceof DataSet) {
                        DataSet ds = (DataSet) dm;
                        double s = 0, s2 = 0;
                        for (int i = 0; i < ds.getNumRows(); i++) for (int j = 0; j < ds.getNumColumns(); j++) { double v = ds.getDouble(i, j); s += v; s2 += v * v; }
                        rep.printf("  ds %d name=%s rows=%d cols=%d vars=%s sum=%.10g sumsq=%.10g first=%.15g%n", k, ds.getName(), ds.getNumRows(), ds.getNumColumns(), ds.getVariableNames(), s, s2, ds.getDouble(0, 0));
                        if (dumpData) {
                            File dd = new File(out, "data_" + tag); dd.mkdirs();
                            PrintWriter pw = new PrintWriter(new FileWriter(new File(dd, String.format("%02d_%s", k, ds.getName()))));
                            pw.println(String.join("\t", ds.getVariableNames()));
                            for (int i = 0; i < ds.getNumRows(); i++) { StringBuilder sb = new StringBuilder(); for (int j = 0; j < ds.getNumColumns(); j++) { if (j > 0) sb.append('\t'); sb.append(Double.toString(ds.getDouble(i, j))); } pw.println(sb); }
                            pw.close();
                        }
                    } else rep.println("  dm " + k + " " + dm.getClass().getName() + " " + dm.getName());
                }
            }
            if (m instanceof KnowledgeBoxModel) { rep.println("knowledge:\n" + ((KnowledgeBoxModel) m).getKnowledge()); }
            if (m instanceof GeneralAlgorithmRunner) {
                GeneralAlgorithmRunner r = (GeneralAlgorithmRunner) m;
                rep.println("algorithm: " + (r.getAlgorithm() == null ? null : r.getAlgorithm().getClass().getName()) + " | " + (r.getAlgorithm() == null ? "" : r.getAlgorithm().getDescription()));
                try { rep.println("algorithm name: " + r.getAlgorithmName()); } catch (Exception e) {}
                Parameters p = r.getParameters();
                TreeMap<String, Object> pm = new TreeMap<>();
                for (String key : p.getParametersNames()) pm.put(key, p.get(key));
                rep.println("parameters(all stored): " + pm);
                if (r.getAlgorithm() != null) {
                    TreeMap<String, Object> used = new TreeMap<>();
                    for (String key : r.getAlgorithm().getParameters()) used.put(key, p.get(key, "(default)"));
                    rep.println("parameters(algorithm): " + used);
                }
                try { rep.println("knowledge: " + r.getKnowledge()); } catch (Exception e) {}
                try { rep.println("userAlgoSelections: " + r.getUserAlgoSelections()); } catch (Exception e) {}
                try { DataModelList dl = r.getDataModelList(); rep.println("runner data: n=" + (dl == null ? 0 : dl.size()) + (dl != null && dl.size() > 0 ? " first=" + dl.get(0).getName() + " vars=" + dl.get(0).getVariableNames() : "")); } catch (Exception e) {}
                List<Graph> gs = r.getGraphs();
                rep.println("n result graphs: " + (gs == null ? 0 : gs.size()));
                if (gs != null) for (int g = 0; g < gs.size(); g++) {
                    Graph gr = gs.get(g);
                    rep.println("graph " + g + ":\n" + gr);
                    String base = tag + (gs.size() > 1 ? "_graph" + g : "");
                    writeGraph(gr, new File(out, base + ".txt"));
                    try (PrintWriter pw = new PrintWriter(new File(out, base + ".dot"))) { pw.print(RunImages.toDot(gr)); }
                    try (PrintWriter pw = new PrintWriter(new File(out, base + ".json"))) {
                        DataModelList dl = r.getDataModelList();
                        pw.println("{");
                        pw.println("  \"session\": \"" + in.getName() + "\",");
                        pw.println("  \"tetradVersion\": \"" + (meta instanceof TetradMetadata ? ((TetradMetadata) meta).getVersion() : "?") + "\",");
                        pw.println("  \"searchBox\": \"" + sn.getDisplayName() + "\",");
                        pw.println("  \"parentBoxes\": \"" + String.join(", ", pn) + "\",");
                        pw.println("  \"algorithm\": \"" + r.getAlgorithm().getClass().getName() + "\",");
                        pw.println("  \"nDatasets\": " + (dl == null ? 0 : dl.size()) + ",");
                        pw.println("  \"firstDataset\": \"" + (dl == null || dl.isEmpty() ? "" : dl.get(0).getName()) + "\",");
                        pw.println("  \"knowledge\": \"" + String.valueOf(r.getKnowledge()).trim().replace("\n", "\\n") + "\",");
                        pw.println("  \"parameters\": {");
                        List<String> ks = new ArrayList<>(pm.keySet());
                        for (int i = 0; i < ks.size(); i++) pw.println("    \"" + ks.get(i) + "\": \"" + pm.get(ks.get(i)) + "\"" + (i < ks.size() - 1 ? "," : ""));
                        pw.println("  },");
                        pw.println("  \"edges\": [");
                        List<String> es = new ArrayList<>(); for (Edge e : gr.getEdges()) es.add("    \"" + e + "\"");
                        Collections.sort(es);
                        pw.println(String.join(",\n", es));
                        pw.println("  ]");
                        pw.println("}");
                    }
                }
            } else if (m instanceof GraphSource) {
                try { Graph gr = ((GraphSource) m).getGraph(); rep.println("graph:\n" + gr); } catch (Exception e) { rep.println("graph err " + e); }
            }
        }
        rep.close();
    }

    static void writeGraph(Graph g, File f) throws IOException {
        PrintWriter pw = new PrintWriter(new FileWriter(f));
        pw.print(GraphUtils.graphToText(g));
        pw.close();
    }
}
