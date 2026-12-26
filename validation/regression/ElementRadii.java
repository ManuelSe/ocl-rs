import com.actelion.research.chem.conf.VDWRadii;

class ElementRadii {
    public static void main(String[] args) {
        for (int z = 1; z <= 118; z++)
            System.out.println(z + " " + VDWRadii.getVDWRadius(z)
                    + " " + VDWRadii.getCovalentRadius(z));
    }
}
