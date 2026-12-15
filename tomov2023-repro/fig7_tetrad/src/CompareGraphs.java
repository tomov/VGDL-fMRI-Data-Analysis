import java.io.File;
import java.util.*;
import edu.cmu.tetrad.graph.*;

/** Compares two Tetrad graph text files edge-by-edge (adjacency + orientation). Exit 0 iff identical. */
public class CompareGraphs {
    public static void main(String[] args) {
        Graph a = GraphUtils.loadGraphTxt(new File(args[0]));
        Graph b = GraphUtils.loadGraphTxt(new File(args[1]));
        Set<String> ea = edges(a), eb = edges(b);
        Set<String> onlyA = new TreeSet<>(ea); onlyA.removeAll(eb);
        Set<String> onlyB = new TreeSet<>(eb); onlyB.removeAll(ea);
        Set<String> na = new TreeSet<>(); for (Node n : a.getNodes()) na.add(n.getName());
        Set<String> nb = new TreeSet<>(); for (Node n : b.getNodes()) nb.add(n.getName());
        boolean same = onlyA.isEmpty() && onlyB.isEmpty() && na.equals(nb);
        System.out.println((same ? "IDENTICAL" : "DIFFERENT") + " nodes=" + na.size() + "/" + nb.size() + " edges=" + ea.size() + "/" + eb.size());
        for (String s : onlyA) System.out.println("  only in " + args[0] + ": " + s);
        for (String s : onlyB) System.out.println("  only in " + args[1] + ": " + s);
        System.exit(same ? 0 : 1);
    }
    static Set<String> edges(Graph g) {
        Set<String> s = new TreeSet<>();
        for (Edge e : g.getEdges()) {
            // canonical form: order by node name, carry endpoints along
            Node x = e.getNode1(), y = e.getNode2(); Endpoint ex = e.getEndpoint1(), ey = e.getEndpoint2();
            if (x.getName().compareTo(y.getName()) > 0) { Node t = x; x = y; y = t; Endpoint te = ex; ex = ey; ey = te; }
            s.add(x.getName() + " " + sym(ex, true) + "-" + sym(ey, false) + " " + y.getName());
        }
        return s;
    }
    static String sym(Endpoint e, boolean left) { return e == Endpoint.ARROW ? (left ? "<" : ">") : e == Endpoint.CIRCLE ? "o" : "-"; }
}
