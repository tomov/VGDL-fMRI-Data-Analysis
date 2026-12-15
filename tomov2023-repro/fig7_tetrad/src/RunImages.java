import java.io.*;
import java.nio.file.*;
import java.util.*;
import edu.cmu.tetrad.algcomparison.algorithm.multi.ImagesSemBic;
import edu.cmu.tetrad.data.*;
import edu.cmu.tetrad.graph.*;
import edu.cmu.tetrad.util.Parameters;

/**
 * Headless IMaGES (SEM BIC) run, mirroring the Tetrad 6.9.0 GUI search boxes used for Fig. 7
 * of Tomov et al. 2023 (Neuron).
 *
 * Usage: RunImages <tablesDir> <outPrefix> [penaltyDiscount=1.0] [--shuffle seed] [--tiers "A B|C D|..."]
 *   tablesDir: directory of tab-separated per-subject tables (header = ROI names), *.txt.
 *              Files are loaded in lexicographic filename order (same as the GUI session).
 *   Writes <outPrefix>.txt (Tetrad graph text), <outPrefix>.edges.tsv, <outPrefix>.dot,
 *   <outPrefix>.params.json
 */
public class RunImages {
    public static void main(String[] args) throws Exception {
        File dir = new File(args[0]);
        String outPrefix = args[1];
        double penalty = 1.0;
        Long shuffleSeed = null;
        String tiers = null; // optional temporal tiers, e.g. "CAL CUN|FFG IOG LING MOG SOG|IFGoperc IFGtriang MFG SFG SMA"
        for (int i = 2; i < args.length; i++) {
            if (args[i].equals("--shuffle")) shuffleSeed = Long.parseLong(args[++i]);
            else if (args[i].equals("--tiers")) tiers = args[++i];
            else penalty = Double.parseDouble(args[i]);
        }
        File[] files = dir.listFiles((d, n) -> n.endsWith(".txt"));
        Arrays.sort(files, Comparator.comparing(File::getName));
        List<DataModel> data = new ArrayList<>();
        List<String> header0 = null;
        for (File f : files) {
            DataSet ds = readTable(f);
            if (header0 == null) header0 = ds.getVariableNames();
            else if (!header0.equals(ds.getVariableNames())) throw new IllegalStateException("Header mismatch in " + f);
            data.add(ds);
        }
        if (shuffleSeed != null) Collections.shuffle(data, new Random(shuffleSeed));

        // Parameter values exactly as stored in the GUI search boxes ("YES!" boxes) of
        // theory_change_flag_109_122_120_121.tet. Only penaltyDiscount, verbose and
        // numberResampling are actually read by ImagesSemBic.search() in 6.9.0; the remaining
        // FGES settings (faithfulnessAssumed, maxDegree, symmetricFirstStep, ...) are listed by
        // the algorithm but not passed to Fges, so FGES defaults apply.
        Parameters p = new Parameters();
        p.set("penaltyDiscount", penalty);
        p.set("semBicStructurePrior", 0.0);
        p.set("semBicRule", 1);
        p.set("faithfulnessAssumed", true);
        p.set("symmetricFirstStep", false);
        p.set("maxDegree", 100);
        p.set("parallelism", 1);
        p.set("randomSelectionSize", 32);
        p.set("numberResampling", 0);
        p.set("percentResampleSize", 90);
        p.set("resamplingWithReplacement", true);
        p.set("resamplingEnsemble", 0);
        p.set("addOriginalDataset", true);
        p.set("numRuns", 1);
        p.set("meekVerbose", false);
        p.set("verbose", false);

        ImagesSemBic alg = new ImagesSemBic();
        if (tiers != null) {
            Knowledge2 k = new Knowledge2(header0);
            String[] ts = tiers.split("\\|");
            for (int t = 0; t < ts.length; t++) for (String v : ts[t].trim().split("\\s+")) k.addToTier(t, v);
            alg.setKnowledge(k);
        }
        long t0 = System.currentTimeMillis();
        Graph g = alg.search(data, p);
        long t1 = System.currentTimeMillis();

        try (PrintWriter pw = new PrintWriter(outPrefix + ".txt")) { pw.print(GraphUtils.graphToText(g)); }
        try (PrintWriter pw = new PrintWriter(outPrefix + ".edges.tsv")) {
            pw.println("node1\tendpoint1\tendpoint2\tnode2\tedge");
            List<String> lines = new ArrayList<>();
            for (Edge e : g.getEdges()) lines.add(e.getNode1().getName() + "\t" + e.getEndpoint1() + "\t" + e.getEndpoint2() + "\t" + e.getNode2().getName() + "\t" + e);
            Collections.sort(lines);
            for (String l : lines) pw.println(l);
        }
        try (PrintWriter pw = new PrintWriter(outPrefix + ".dot")) { pw.print(toDot(g)); }
        try (PrintWriter pw = new PrintWriter(outPrefix + ".params.json")) {
            pw.println("{");
            pw.println("  \"tetradVersion\": \"" + edu.cmu.tetrad.util.Version.currentViewableVersion() + "\",");
            pw.println("  \"algorithm\": \"" + alg.getClass().getName() + "\",");
            pw.println("  \"description\": \"" + alg.getDescription() + "\",");
            pw.println("  \"tablesDir\": \"" + dir.getAbsolutePath() + "\",");
            pw.println("  \"nDatasets\": " + data.size() + ",");
            int rows = 0; for (DataModel d : data) rows += ((DataSet) d).getNumRows();
            pw.println("  \"totalRows\": " + rows + ",");
            pw.println("  \"variables\": \"" + String.join(" ", header0) + "\",");
            pw.println("  \"shuffleSeed\": " + shuffleSeed + ",");
            pw.println("  \"tiers\": " + (tiers == null ? "null" : "\"" + tiers + "\"") + ",");
            pw.println("  \"runtimeMs\": " + (t1 - t0) + ",");
            List<String> keys = new ArrayList<>(p.getParametersNames()); Collections.sort(keys);
            pw.println("  \"parameters\": {");
            for (int i = 0; i < keys.size(); i++) pw.println("    \"" + keys.get(i) + "\": \"" + p.get(keys.get(i)) + "\"" + (i < keys.size() - 1 ? "," : ""));
            pw.println("  }");
            pw.println("}");
        }
        System.out.println(GraphUtils.graphToText(g));
    }

    static DataSet readTable(File f) throws IOException {
        List<String> lines = Files.readAllLines(f.toPath());
        String[] h = lines.get(0).trim().split("\t");
        List<Node> vars = new ArrayList<>();
        for (String s : h) vars.add(new ContinuousVariable(s.trim()));
        List<double[]> rows = new ArrayList<>();
        for (int i = 1; i < lines.size(); i++) {
            String l = lines.get(i);
            if (l.trim().isEmpty()) continue;
            String[] t = l.trim().split("\t");
            if (t.length != h.length) throw new IllegalStateException(f + " line " + (i + 1) + ": " + t.length + " cols");
            double[] r = new double[t.length];
            for (int j = 0; j < t.length; j++) r[j] = Double.parseDouble(t[j].trim());
            rows.add(r);
        }
        DataSet ds = new BoxDataSet(new DoubleDataBox(rows.toArray(new double[0][])), vars);
        ds.setName(f.getName());
        return ds;
    }

    /** Graphviz rendering of a CPDAG: directed edges as arrows, undirected edges without arrowheads. */
    static String toDot(Graph g) {
        StringBuilder sb = new StringBuilder("digraph G {\n  graph [rankdir=TB];\n  node [shape=ellipse, fontname=Helvetica];\n");
        for (Node n : g.getNodes()) sb.append("  \"").append(n.getName()).append("\";\n");
        // Layout hint: one row per level of the putative cortical hierarchy (prefrontal on top,
        // occipitotemporal in the middle, early visual at the bottom). Purely cosmetic.
        String[][] rows = {{"IFGtriang", "IFGoperc", "MFG", "SFG", "SMA", "PreCG"}, {"SOG", "MOG", "IOG", "FFG", "LING"}, {"CAL", "CUN"}};
        for (String[] row : rows) {
            StringBuilder r = new StringBuilder("  { rank=same;");
            int k = 0;
            for (String v : row) if (g.getNode(v) != null) { r.append(" \"").append(v).append("\";"); k++; }
            if (k > 1) sb.append(r).append(" }\n");
        }
        List<String> es = new ArrayList<>();
        for (Edge e : g.getEdges()) {
            Node a = e.getNode1(), b = e.getNode2();
            Endpoint ea = e.getEndpoint1(), eb = e.getEndpoint2();
            if (ea == Endpoint.TAIL && eb == Endpoint.ARROW) es.add("  \"" + a.getName() + "\" -> \"" + b.getName() + "\";");
            else if (ea == Endpoint.ARROW && eb == Endpoint.TAIL) es.add("  \"" + b.getName() + "\" -> \"" + a.getName() + "\";");
            else if (ea == Endpoint.TAIL && eb == Endpoint.TAIL) es.add("  \"" + a.getName() + "\" -> \"" + b.getName() + "\" [dir=none];");
            else es.add("  \"" + a.getName() + "\" -> \"" + b.getName() + "\" [dir=both, arrowhead=" + ah(eb) + ", arrowtail=" + ah(ea) + "];");
        }
        Collections.sort(es);
        for (String s : es) sb.append(s).append('\n');
        return sb.append("}\n").toString();
    }
    static String ah(Endpoint e) { return e == Endpoint.ARROW ? "normal" : e == Endpoint.CIRCLE ? "odot" : "none"; }
}
