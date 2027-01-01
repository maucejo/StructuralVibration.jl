// Schematic figures of the documentation, drawn with CeTZ
#import "@preview/cetz:0.5.3"
#import cetz.draw

#let _thick = 1.2pt
#let _arrow = (end: "stealth", fill: black, scale: 1.1)

// Horizontal spring between two points, with straight ends of length `lead`
#let _spring(start, end, turns: 7, amplitude: 0.28, lead: 0.3) = {
  let (x0, y) = start
  let (x1, _) = end
  let step = (x1 - x0 - 2 * lead) / (2 * turns)
  let teeth = range(2 * turns).map(i => (
    x0 + lead + (i + 0.5) * step,
    y + if calc.even(i) { amplitude } else { -amplitude },
  ))
  draw.line(start, (x0 + lead, y), ..teeth, (x1 - lead, y), end, stroke: (thickness: _thick, join: "round"))
}

// Horizontal viscous damper between two points
#let _damper(start, end, height: 0.5, depth: 0.4) = {
  let (x0, y) = start
  let (x1, _) = end
  let xc = (x0 + x1 - depth) / 2
  let piston = xc + 0.55 * depth
  draw.line(start, (xc, y))
  draw.line((xc + depth, y + height / 2), (xc, y + height / 2), (xc, y - height / 2), (xc + depth, y - height / 2))
  draw.line((piston, y + 0.3 * height), (piston, y - 0.3 * height))
  draw.line((piston, y), end)
}

// Mass whose lower left corner is `(x, y)`, with the arrow of its displacement
#let _mass(x, y, width, height, label, displacement) = {
  let (xm, top) = (x + width / 2, y + height)
  draw.rect((x, y), (x + width, top))
  draw.content((xm, y + height / 2), label)
  draw.line((xm, top), (xm, top + 0.9), (xm + 0.55, top + 0.9), mark: _arrow)
  draw.content((xm + 0.65, top + 0.9), displacement, anchor: "west")
}

// Sdof system: mass, spring and viscous damper
#let sdof-system = cetz.canvas({
  draw.set-style(stroke: _thick)
  draw.rect((-0.2, 0), (0, 2.2), fill: black)
  _spring((0, 1.6), (4.2, 1.6))
  draw.content((2.1, 2.2), $k$)
  _damper((0, 0.6), (4.2, 0.6))
  draw.content((2.1, 0.05), $c$)
  _mass(4.2, 0, 1.6, 2.2, $m$, $x(t)$)
})

// Chain of N masses connected by N - 1 springs
#let mdof-system = cetz.canvas({
  draw.set-style(stroke: _thick)
  let (w, h, l) = (1.3, 1.7, 1.9) // Width and height of the masses, length of the springs
  let gap = 1.2 // Space for the dots
  let pitch = w + 2 * l + gap
  let y = h / 2

  _mass(0, 0, w, h, $m_1$, $x_1 (t)$)
  _mass(pitch, 0, w, h, $m_j$, $x_j (t)$)
  _mass(2 * pitch, 0, w, h, $m_N$, $x_N (t)$)

  for (x, left, right) in ((w, $k_1$, $k_(j - 1)$), (pitch + w, $k_j$, $k_(N - 1)$)) {
    for (start, label) in ((x, left), (x + l + gap, right)) {
      _spring((start, y), (start + l, y), amplitude: 0.25, lead: 0.2)
      draw.content((start + l / 2, y + 0.55), label)
    }
    for i in (-1, 0, 1) {
      draw.circle((x + l + gap / 2 + 0.32 * i, y), radius: 0.09, fill: black, stroke: none)
    }
  }
})

// Nyquist circle of an admittance, with the angles used by the circle fit method
#let nyquist-circle = cetz.canvas({
  draw.set-style(stroke: _thick)
  let R = 2.5
  let angle-c = 54deg
  let center = (0, -R)
  let point = (R * calc.sin(angle-c), -R * (1 + calc.cos(angle-c)))

  // Axes
  draw.line((-4.2, 0), (4.2, 0), mark: _arrow)
  draw.content((4.3, 0), $op("Re")[H_(p q)(omega)]$, anchor: "west")
  draw.line((0, -5.8), (0, 0.9), mark: _arrow)
  draw.content((0, 1), $op("Im")[H_(p q)(omega)]$, anchor: "south")

  draw.circle(center, radius: R)
  draw.line((0, 0), point, center)

  // Angles: by the inscribed angle theorem, psi = 90° - theta / 2
  let angle-o = 90deg - angle-c / 2
  draw.arc((0, 0), start: 0deg, stop: -angle-o, radius: 0.55, anchor: "origin")
  draw.content((0.8 * calc.cos(angle-o / 2), -0.8 * calc.sin(angle-o / 2)), $psi$)
  draw.arc(center, start: -90deg, stop: angle-c - 90deg, radius: 0.5, anchor: "origin")
  draw.content((0.75 * calc.sin(angle-c / 2), -R - 0.75 * calc.cos(angle-c / 2)), $theta$)

  for p in (center, point) { draw.circle(p, radius: 0.08, fill: black) }
  draw.content((0.1, 0.22), $O$, anchor: "west")
  draw.content((-0.15, -R + 0.1), $C$, anchor: "east")
  draw.content((point.at(0) + 0.1, point.at(1) - 0.25), $H_(p q)(omega)$, anchor: "west")

  // Direction of increasing frequencies
  draw.arc((-1.8, -R), start: 270deg, stop: 90deg, radius: 0.38, anchor: "origin", mark: _arrow)
  draw.content((-1.8, -R), $omega$)
})
