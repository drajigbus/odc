#!/usr/bin/env julia
# Dessine l'arbre de branch-and-bound a partir de la trace de bb_cflp (option --trace).
# Julia pur : bibliotheque standard uniquement (Printf), aucun paquet a installer.
# Sortie : une figure SVG (ouvrable dans un navigateur) et, en option, un tikzpicture.
#
# Usage (shell, depuis le dossier contenant bb_cflp et data/) :
#   ./bb_cflp data/didactique.txt --trace | julia visualiser_arbre.jl -o arbre.svg
#   ./bb_cflp data/didactique.txt --trace | julia visualiser_arbre.jl -o arbre.svg --tikz arbre.tex
#   julia visualiser_arbre.jl trace.txt -o arbre.svg --titre "Mon arbre"
#
# Usage (REPL Julia, dossier de depart = celui de ce fichier ; rien a charger avant) :
#   julia> include("visualiser_arbre.jl")
#   julia> tracer_arbre("trace.txt", "arbre.svg"; tikz_fichier="arbre.tex")
#
# Modes (automatiques selon la taille) :
#   <= 24 noeuds   : arbre detaille (boite par noeud : borne, vecteur y, statut)
#   <= 800 noeuds  : arbre compact (un point par noeud)
#   au-dela        : histogramme des statuts par profondeur
# Le panneau du bas montre l'evolution de l'incumbent (UB) en fonction des noeuds resolus.
# Le statut n'est jamais code par la couleur seule : symbole + libelle + style de bordure.

using Printf

# ---------------------------------------------------------------- statuts
const ORDRE = [:branche, :infaisable, :borne, :entier, :optimum]
# statut => (libelle, symbole, bordure, fond, style de trait SVG)
const STATUTS = Dict(
    :branche    => ("branchement (y fractionnaire)", "▼", "#2a78d6", "#dbe9fb", ""),
    :infaisable => ("infaisable",                    "✕", "#d03b3b", "#fbe0e0", "7 4"),
    :borne      => ("élagué par la borne",           "✂", "#6b6a66", "#ececea", "2 3"),
    :entier     => ("entier : nouvel incumbent",     "✓", "#0ca30c", "#dff3df", ""),
    :optimum    => ("optimum final",                 "★", "#0ca30c", "#b9e6b9", ""),
)
const INK, INK2, GRID = "#0b0b0b", "#52514e", "#d9d8d4"
const POLICE = "DejaVu Sans, Helvetica, Arial, sans-serif"

# ---------------------------------------------------------------- noeuds
mutable struct Noeud
    nid::String
    prof::Int
    fix::String
    z::Union{Float64,Nothing}
    y::Union{Vector{Float64},Nothing}
    statut::Union{Symbol,Nothing}
    branche::Union{Int,Nothing}
    sans_lp::Bool
    parent::Union{Noeud,Nothing}
    fils::Vector{Noeud}
    var::Int
    val::Char
    x::Float64
    tikz::String
end

function Noeud(nid, prof, fix, texte)
    nd = Noeud(nid, prof, fix, nothing, nothing, nothing, nothing, false,
               nothing, Noeud[], -1, '?', 0.0, "")
    m = match(r"^z = ([\d.]+)\s+y = \[(.*)\]", texte)
    if m !== nothing
        nd.z = parse(Float64, m.captures[1])
        nd.y = [parse(Float64, v) for v in split(m.captures[2])]
    elseif startswith(texte, "relaxation infaisable")
        nd.statut = :infaisable
    elseif startswith(texte, "elague sans LP")
        nd.statut, nd.sans_lp = :borne, true
        occursin("propagation", texte) && (nd.statut = :infaisable)
        m2 = match(r"borne du pere ([\d.]+)", texte)
        m2 !== nothing && (nd.z = parse(Float64, m2.captures[1]))
    end
    return nd
end

label(nd) = nd.nid != "-" ? "N" * nd.nid : "∅"
statut(nd) = something(nd.statut, :borne)

# ---------------------------------------------------------------- lecture
function lire(flux)
    noeuds, ub_hist = Noeud[], Tuple{Int,Float64}[]
    dernier = nothing
    for ligne in eachline(flux)
        m = match(r"^\s+N(\d+|-) prof=(\d+) fix=(\S+) : (.*)$", ligne)
        if m !== nothing
            dernier = Noeud(String(m.captures[1]), parse(Int, m.captures[2]),
                            String(m.captures[3]), strip(String(m.captures[4])))
            push!(noeuds, dernier)
            continue
        end
        m = match(r"^\s+-> branchement sur y_(\d+)", ligne)
        if m !== nothing && dernier !== nothing
            dernier.branche = parse(Int, m.captures[1])
            dernier.statut = :branche
            continue
        end
        m = match(r"^\s+\[incumbent\] noeud (\d+) .*UB = ([\d.]+)", ligne)
        if m !== nothing
            i = findlast(nd -> nd.nid == m.captures[1], noeuds)
            i !== nothing && (noeuds[i].statut = :entier)
            push!(ub_hist, (parse(Int, m.captures[1]), parse(Float64, m.captures[2])))
            continue
        end
        m = match(r"^\s+\[heuristique\] noeud (\d+) : incumbent = ([\d.]+)", ligne)
        if m !== nothing
            push!(ub_hist, (parse(Int, m.captures[1]), parse(Float64, m.captures[2])))
        end
    end
    for nd in noeuds   # resolu, ni entier ni ramifie : elague par la borne
        nd.statut === nothing && nd.z !== nothing && (nd.statut = :borne)
    end
    entiers = filter(nd -> nd.statut === :entier, noeuds)
    isempty(entiers) || (entiers[end].statut = :optimum)
    return noeuds, ub_hist
end

# ---------------------------------------------------------------- structure de l'arbre
function relier(noeuds)
    par_fix = Dict{String,Noeud}(nd.fix => nd for nd in noeuds if nd.branche !== nothing)
    racine = nothing
    for nd in noeuds
        trouve = false
        cs = collect(nd.fix)
        for p in eachindex(cs)
            cs[p] == '.' && continue
            c = cs[p]
            cs[p] = '.'
            q = get(par_fix, String(cs), nothing)
            cs[p] = c
            if q !== nothing && q.branche == p - 1
                nd.parent, nd.var, nd.val = q, p - 1, c
                push!(q.fils, nd)
                trouve = true
                break
            end
        end
        trouve || racine === nothing && (racine = nd)
    end
    for nd in noeuds   # y_k = 1 a gauche, y_k = 0 a droite
        sort!(nd.fils, by = f -> -parse(Int, string(f.val)))
    end
    return racine
end

function placer(racine)
    compteur = Ref(0)
    function rec(nd)
        if isempty(nd.fils)
            nd.x = compteur[]
            compteur[] += 1
        else
            foreach(rec, nd.fils)
            nd.x = sum(f.x for f in nd.fils) / length(nd.fils)
        end
    end
    rec(racine)
    return compteur[]
end

# ---------------------------------------------------------------- petits outils SVG
esc(s) = replace(string(s), "&" => "&amp;", "<" => "&lt;", ">" => "&gt;")
f1(x) = @sprintf("%.1f", x)

function texte(io, x, y, s; taille=12, couleur=INK, ancre="middle", gras=false, rot=nothing)
    tr = rot === nothing ? "" : @sprintf(" transform=\"rotate(%d %.1f %.1f)\"", rot, x, y)
    println(io, "<text x=\"", f1(x), "\" y=\"", f1(y), "\" font-size=\"", taille, "\" fill=\"",
            couleur, "\" text-anchor=\"", ancre, "\"", gras ? " font-weight=\"bold\"" : "", tr,
            " dominant-baseline=\"central\">", esc(s), "</text>")
end

function trait(io, x1, y1, x2, y2; couleur=INK2, epaisseur=1.3, dash="")
    println(io, "<line x1=\"", f1(x1), "\" y1=\"", f1(y1), "\" x2=\"", f1(x2), "\" y2=\"", f1(y2),
            "\" stroke=\"", couleur, "\" stroke-width=\"", epaisseur, "\"",
            isempty(dash) ? "" : " stroke-dasharray=\"$dash\"", "/>")
end

function ticks(lo, hi, n=5)
    span = hi - lo
    pas = 10.0^floor(log10(span / n))
    for k in (1, 2, 5, 10)
        span / (pas * k) <= n && (pas *= k; break)
    end
    return collect(ceil(lo / pas) * pas : pas : hi + 1e-9 * pas)
end
fmt_tick(v) = @sprintf("%g", v)

# ---------------------------------------------------------------- panneau UB
function panneau_ub(io, ub_hist, nb_res, g, haut, bas)
    gauche, droite = g
    isempty(ub_hist) && return
    xs = vcat(0, [h[1] for h in ub_hist], nb_res)
    ys = vcat(ub_hist[1][2], [h[2] for h in ub_hist], ub_hist[end][2])
    xmax = max(nb_res, 1) + 0.5
    lo, hi = minimum(ys), maximum(ys)
    if hi - lo < 1e-9
        lo, hi = lo - 1, hi + 1
    else
        marge = 0.12 * (hi - lo)
        lo, hi = lo - marge, hi + marge
    end
    px(x) = gauche + (droite - gauche) * x / xmax
    py(y) = bas - (bas - haut) * (y - lo) / (hi - lo)
    for t in ticks(lo, hi, 4)
        trait(io, gauche, py(t), droite, py(t); couleur=GRID, epaisseur=0.8)
        texte(io, gauche - 8, py(t), fmt_tick(t); taille=11, couleur=INK2, ancre="end")
    end
    trait(io, gauche, bas, droite, bas; couleur=GRID, epaisseur=1)
    trait(io, gauche, haut, gauche, bas; couleur=GRID, epaisseur=1)
    for t in ticks(0, xmax, 8)
        trait(io, px(t), bas, px(t), bas + 4; couleur=GRID, epaisseur=1)
        texte(io, px(t), bas + 16, fmt_tick(t); taille=11, couleur=INK2)
    end
    d = @sprintf("M%.1f,%.1f", px(xs[1]), py(ys[1]))
    for i in 2:length(xs)
        d *= @sprintf(" H%.1f V%.1f", px(xs[i]), py(ys[i]))
    end
    println(io, "<path d=\"", d, "\" fill=\"none\" stroke=\"#2a78d6\" stroke-width=\"2\"/>")
    for (i, (n, v)) in enumerate(ub_hist)
        println(io, "<circle cx=\"", f1(px(n)), "\" cy=\"", f1(py(v)),
                "\" r=\"5\" fill=\"#2a78d6\" stroke=\"white\" stroke-width=\"2\"/>")
        texte(io, px(n) + 8, py(v) - 9 - 12 * ((i - 1) % 2), @sprintf("%.2f", v);
              taille=11, ancre="start")
    end
    texte(io, (gauche + droite) / 2, bas + 38, "nœuds résolus"; taille=12, couleur=INK2)
    texte(io, gauche - 52, (haut + bas) / 2, "incumbent (UB)"; taille=12, couleur=INK2, rot=-90)
end

# ---------------------------------------------------------------- legende
function legende(io, presents, x0, y)
    x = x0
    for s in ORDRE
        s in presents || continue
        lib, sym, bord, fond, dash = STATUTS[s]
        println(io, "<circle cx=\"", f1(x + 7), "\" cy=\"", f1(y), "\" r=\"6\" fill=\"", fond,
                "\" stroke=\"", bord, "\" stroke-width=\"2\"",
                isempty(dash) ? "" : " stroke-dasharray=\"$dash\"", "/>")
        t = sym * "  " * lib
        texte(io, x + 20, y, t; taille=11.5, couleur=INK2, ancre="start")
        x += 34 + 6.6 * length(t)
    end
end

# ---------------------------------------------------------------- dessin
function dessiner(noeuds, ub_hist, racine, sortie, titre)
    nl = placer(racine)
    profmax = maximum(n.prof for n in noeuds)
    nb_res = count(n -> !n.sans_lp, noeuds)
    detail = length(noeuds) <= 24
    compact = length(noeuds) <= 800

    ml, mr = 95, 45
    cw = detail ? 150.0 : 0.0
    W = detail ? max(900.0, ml + mr + cw * nl) : 1100.0
    detail || compact && (cw = (W - ml - mr) / nl)
    rh = detail ? 125.0 : (compact ? 55.0 : 40.0)
    ttop = 80.0
    tbas = ttop + rh * (profmax + 1)
    uhaut = tbas + 40
    ubas = uhaut + 210
    H = ubas + 70

    px(x) = ml + (x + 0.5) * cw
    py(p) = ttop + (p + 0.5) * rh

    io = IOBuffer()
    println(io, "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"", round(Int, W), "\" height=\"",
            round(Int, H), "\" viewBox=\"0 0 ", round(Int, W), " ", round(Int, H),
            "\" font-family=\"", POLICE, "\">")
    println(io, "<rect width=\"100%\" height=\"100%\" fill=\"white\"/>")
    texte(io, 20, 24, titre; taille=18, gras=true, ancre="start")
    legende(io, Set(statut(n) for n in noeuds), 20, 52)

    if detail || compact
        for nd in noeuds
            nd.parent === nothing && continue
            trait(io, px(nd.parent.x), py(nd.parent.prof), px(nd.x), py(nd.prof))
        end
        if detail
            for nd in noeuds
                nd.parent === nothing && continue
                xm = (px(nd.parent.x) + px(nd.x)) / 2
                ym = (py(nd.parent.prof) + py(nd.prof)) / 2
                un = nd.val == '1'
                lbl = "y$(nd.var)=$(nd.val)"
                wl = 7.2 * length(lbl) + 6
                xl = un ? xm - 5 - wl : xm + 5
                println(io, "<rect x=\"", f1(xl), "\" y=\"", f1(ym - 9), "\" width=\"", f1(wl),
                        "\" height=\"18\" fill=\"white\"/>")
                texte(io, xl + wl / 2, ym, lbl; taille=12)
            end
        end
        for nd in noeuds
            s = statut(nd)
            _, sym, bord, fond, dash = STATUTS[s]
            x, y = px(nd.x), py(nd.prof)
            dattr = isempty(dash) ? "" : " stroke-dasharray=\"$dash\""
            if detail
                w, h = 112.0, 66.0
                println(io, "<rect x=\"", f1(x - w / 2), "\" y=\"", f1(y - h / 2), "\" width=\"", w,
                        "\" height=\"", h, "\" rx=\"9\" fill=\"", fond, "\" stroke=\"", bord,
                        "\" stroke-width=\"2.4\"", dattr, "/>")
                if nd.sans_lp
                    ztxt = nd.z !== nothing ? @sprintf("≥ UB (père %.2f)", nd.z) : "∅"
                else
                    ztxt = nd.z !== nothing ? @sprintf("z = %.2f", nd.z) : "infaisable"
                end
                texte(io, x, y - 19, label(nd) * "  " * sym; taille=13, gras=true)
                texte(io, x, y - 1, ztxt; taille=12)
                if nd.y !== nothing
                    ty = "(" * join((@sprintf("%g", round(v, digits=2)) for v in nd.y), ",") * ")"
                    texte(io, x, y + 18, ty; taille=10, couleur=INK2)
                end
            else
                r = length(noeuds) < 300 ? 7 : 5
                println(io, "<circle cx=\"", f1(x), "\" cy=\"", f1(y), "\" r=\"", r, "\" fill=\"",
                        s == :optimum ? bord : fond, "\" stroke=\"", bord,
                        "\" stroke-width=\"1.8\"", dattr, "/>")
            end
        end
        for p in 0:profmax
            texte(io, 12, py(p), "prof. $p"; taille=11, couleur=INK2, ancre="start")
        end
    else
        # histogramme des statuts par profondeur
        cpt = [Dict(s => 0 for s in ORDRE) for _ in 0:profmax]
        for n in noeuds
            cpt[n.prof+1][statut(n)] += 1
        end
        vmax = maximum(sum(values(c)) for c in cpt)
        sx(v) = ml + (W - ml - mr) * v / vmax
        for t in ticks(0, vmax, 8)
            trait(io, sx(t), ttop, sx(t), tbas; couleur=GRID, epaisseur=0.8)
            texte(io, sx(t), tbas + 12, fmt_tick(t); taille=11, couleur=INK2)
        end
        for p in 0:profmax
            cumul = 0
            for s in ORDRE
                v = cpt[p+1][s]
                v == 0 && continue
                _, _, bord, fond, dash = STATUTS[s]
                println(io, "<rect x=\"", f1(sx(cumul)), "\" y=\"", f1(ttop + p * rh + 0.15 * rh),
                        "\" width=\"", f1(sx(cumul + v) - sx(cumul)), "\" height=\"", f1(0.7 * rh),
                        "\" fill=\"", fond, "\" stroke=\"", bord, "\" stroke-width=\"1.2\"",
                        isempty(dash) ? "" : " stroke-dasharray=\"$dash\"", "/>")
                cumul += v
            end
            texte(io, ml - 8, py(p), string(p); taille=11, couleur=INK2, ancre="end")
        end
        texte(io, 12, ttop - 10, "profondeur"; taille=11, couleur=INK2, ancre="start")
        texte(io, (ml + W - mr) / 2, tbas + 30, "nombre de nœuds"; taille=12, couleur=INK2)
    end

    panneau_ub(io, ub_hist, nb_res, (ml, W - mr), uhaut, ubas)
    println(io, "</svg>")
    write(sortie, take!(io))
end

# ---------------------------------------------------------------- TikZ
function tikz(noeuds, racine, sortie)
    placer(racine)
    ech_x, ech_y = 2.55, 2.35
    cols = Dict(:branche => ("blue!70!black", "blue!8"), :infaisable => ("red!75!black", "red!8"),
                :borne => ("gray", "gray!15"), :entier => ("green!50!black", "green!10"),
                :optimum => ("green!50!black", "green!25"))
    sym = Dict(:branche => raw"$\triangledown$", :infaisable => raw"$\times$",
               :borne => raw"$\geq$ UB", :entier => raw"$\checkmark$", :optimum => raw"$\star$")
    sty = Dict(:branche => "solid", :infaisable => "dashed", :borne => "dotted",
               :entier => "solid", :optimum => "solid")
    L = String[
        @sprintf("\\begin{tikzpicture}[x=%.2fcm,y=%.2fcm,", ech_x, ech_y) *
        raw"nd/.style={rounded corners=3pt,line width=1.1pt,align=center,inner sep=2.5pt,font=\footnotesize},ar/.style={line width=0.7pt,gray!70!black}]"]
    for (i, nd) in enumerate(noeuds)
        s = statut(nd)
        bord, fond = cols[s]
        zt = if nd.z !== nothing && !nd.sans_lp
            "\$z=" * @sprintf("%.2f", nd.z) * "\$"
        elseif s == :infaisable
            "infaisable"
        else
            raw"borne p\`ere " * @sprintf("%.2f", something(nd.z, 0.0))
        end
        y = nd.y === nothing ? "" :
            raw"\\{\scriptsize $y=(" * join((@sprintf("%g", round(v, digits=2)) for v in nd.y), ",") * ")\$}"
        nd.tikz = "n$(i - 1)"
        lab = nd.nid == "-" ? raw"$\emptyset$" : "N" * nd.nid
        push!(L, "\\node[nd,draw=$bord,fill=$fond,$(sty[s])] ($(nd.tikz)) at (" *
                 @sprintf("%.3f", nd.x) * ",$(-nd.prof)) {\\textbf{$lab} $(sym[s])\\\\$zt$y};")
    end
    for nd in noeuds
        nd.parent === nothing && continue
        pos = nd.val == '1' ? "left" : "right"
        push!(L, "\\draw[ar] ($(nd.parent.tikz)) -- node[midway,$pos,font=\\scriptsize,fill=white,inner sep=1pt]" *
                 " {\$y_{$(nd.var)}\\!=\\!$(nd.val)\$} ($(nd.tikz));")
    end
    push!(L, raw"\end{tikzpicture}")
    write(sortie, join(L, "\n") * "\n")
end

# ---------------------------------------------------------------- point d'entree
function main(args)
    trace, sortie, ftikz, titre = nothing, "arbre.svg", nothing, "Arbre de branch-and-bound"
    i = 1
    while i <= length(args)
        a = args[i]
        if a in ("-h", "--help")
            println("Usage : julia visualiser_arbre.jl [trace.txt] [-o arbre.svg] [--tikz arbre.tex] [--titre \"...\"]")
            println("Sans fichier de trace, lit l'entree standard.")
            return
        elseif a in ("-o", "--sortie")
            sortie = args[i+=1]
        elseif a == "--tikz"
            ftikz = args[i+=1]
        elseif a == "--titre"
            titre = args[i+=1]
        else
            trace = a
        end
        i += 1
    end
    endswith(lowercase(sortie), ".svg") ||
        @warn "la sortie est toujours au format SVG ; utilisez un nom en .svg" sortie
    noeuds, ub_hist = trace === nothing ? lire(stdin) : open(lire, trace)
    isempty(noeuds) && (println(stderr, "Aucun noeud dans la trace : lancer bb_cflp avec --trace."); exit(1))
    racine = relier(noeuds)
    dessiner(noeuds, ub_hist, racine, sortie, titre)
    ftikz === nothing || tikz(noeuds, racine, ftikz)
    println(length(noeuds), " noeuds ; figure : ", sortie)
end

# Fonction utilisable depuis le REPL
function tracer_arbre(trace::AbstractString, sortie::AbstractString="arbre.svg";
                      tikz_fichier=nothing, titre="Arbre de branch-and-bound")
    noeuds, ub_hist = open(lire, trace)
    isempty(noeuds) && error("Aucun noeud dans la trace : lancer bb_cflp avec --trace.")
    racine = relier(noeuds)
    dessiner(noeuds, ub_hist, racine, sortie, titre)
    tikz_fichier === nothing || tikz(noeuds, racine, tikz_fichier)
    println(length(noeuds), " noeuds ; figure : ", sortie)
    return noeuds
end

if abspath(PROGRAM_FILE) == @__FILE__()
    main(ARGS)
end
