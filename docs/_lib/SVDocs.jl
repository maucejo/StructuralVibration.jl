"""
Helpers used by the documentation notebooks.

The module is loaded by the Julia kernel before the first chunk is executed (see
`build.py`). It converts Julia docstrings and small tables into Typst markup, and
defines the figure theme shared by all the pages.
"""
module SVDocs

import Markdown
import CairoMakie
import Pkg

export apidoc, pretty_table, dependencies

# --- Docstrings -------------------------------------------------------------

quoted(s) = string('"', replace(string(s), "\\" => "\\\\", "\"" => "\\\"", "\n" => "\\n", "\t" => "\\t", "\r" => ""), '"')

"""
    apidoc(doc)

Print a docstring, as returned by `@doc`, as Typst markup
"""
function apidoc(doc)
    occursin("No documentation found", sprint(show, MIME("text/plain"), doc)) && error("Missing docstring")
    println(block(doc))
end

children(x) = x isa AbstractVector ? x : [x]
blocks(x) = join((block(c) for c in children(x)), "\n\n")
inlines(x) = join((inline(c) for c in children(x)))

block(d::Markdown.MD) = blocks(d.content)
block(d::Base.Docs.DocStr) = block(Base.Docs.parsedoc(d))
block(p::Markdown.Paragraph) = inlines(p.content)
block(h::Markdown.Header) = "#strong[$(inlines(h.text))]"
block(c::Markdown.Code) = "#raw($(quoted(rstrip(c.code))), block: true, lang: \"jl\")"
block(q::Markdown.BlockQuote) = "#quote(block: true)[$(blocks(q.content))]"
block(::Markdown.HorizontalRule) = "#line(length: 100%)"
block(l::Markdown.LaTeX) = "#raw($(quoted(l.formula)), block: true)"
block(a::Markdown.Admonition) = "#quote(block: true)[#strong($(quoted(a.title))) \\ $(blocks(a.content))]"
function block(l::Markdown.List)
    items = join(("[$(blocks(item))]" for item in l.items), ", ")
    return Markdown.isordered(l) ? "#enum(start: $(l.ordered), $items)" : "#list($items)"
end
function block(t::Markdown.Table)
    ncol = length(first(t.rows))
    cells = join(("[$(inlines(c))]" for row in t.rows for c in row), ", ")
    return "#table(columns: $ncol, $cells)"
end
block(x) = inline(x)

inline(s::AbstractString) = "#$(quoted(s));"
inline(c::Markdown.Code) = "#raw($(quoted(c.code)));"
inline(b::Markdown.Bold) = "#strong[$(inlines(b.text))];"
inline(i::Markdown.Italic) = "#emph[$(inlines(i.text))];"
inline(l::Markdown.Link) = startswith(l.url, r"https?:") ? "#link($(quoted(l.url)))[$(inlines(l.text))];" : inlines(l.text)
inline(l::Markdown.LaTeX) = "#raw($(quoted(l.formula)));"
inline(::Markdown.LineBreak) = "#linebreak();"
inline(f::Markdown.Footnote) = "#$(quoted("[$(f.id)]"));"
inline(x) = "#$(quoted(sprint(show, MIME("text/plain"), x)));"

# --- Tables -----------------------------------------------------------------

"""
    pretty_table(data; column_labels, alignment)

Print a matrix as a Typst table. It has the same signature as `PrettyTables.pretty_table`,
so that the code displayed in the pages also works in a Julia session.
"""
function pretty_table(data::AbstractMatrix; column_labels, alignment = :c)
    cell(x) = "[$(inline(string(x)))]"
    header = join(cell.(column_labels), ", ")
    body = join((cell(x) for row in eachrow(data) for x in row), ", ")
    println("#table(columns: $(size(data, 2)), table.header($header), $body)")
end

# --- Environment ------------------------------------------------------------

"""
    dependencies()

Print the version of the package used to build the site, and of its direct dependencies
"""
function dependencies()
    deps = Pkg.dependencies()
    sv = only(d for d in values(deps) if d.name == "StructuralVibration")
    println("StructuralVibration v", sv.version)
    for (name, uuid) in sort!(collect(sv.dependencies))
        v = deps[uuid].version
        println("  ", name, isnothing(v) ? "" : " v$v")
    end
end

# --- Figures ----------------------------------------------------------------

const PALETTE = ["#2563A8", "#C1002A", "#1F8A70", "#E08A00", "#6B4FA0", "#405A68"]

function set_figure_theme!()
    CairoMakie.activate!(type = "png", px_per_unit = 2.5)

    grid = (xgridcolor = "#E6EAEE", ygridcolor = "#E6EAEE")
    spines = (leftspinecolor = "#8494A0", bottomspinecolor = "#8494A0", rightspinevisible = false, topspinevisible = false)
    ticks = (xtickcolor = "#8494A0", ytickcolor = "#8494A0", xticksize = 4, yticksize = 4)

    CairoMakie.set_theme!(;
        size = (720, 440),
        fontsize = 15,
        textcolor = "#22384A",
        linewidth = 1.8,
        backgroundcolor = :white,
        palette = (color = PALETTE, patchcolor = PALETTE),
        Axis = (; grid..., spines..., ticks..., titlegap = 10),
        Legend = (framecolor = "#D5DCE2", padding = (10, 10, 6, 6)),
    )
end

end # module
