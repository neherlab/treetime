#![crate_type = "lib"]
#![warn(no_comments)]

macro_rules! rendered_struct {
    ($name:ident) => {
        #[derive(Debug)]
        pub struct $name {
            /// Rendered field of a generated struct
            pub shown: u32,
        }
    };
}

rendered_struct!(First);
rendered_struct!(Second);

macro_rules! rendered_enum {
    ($name:ident { $($(#[$doc:meta])* $variant:ident),* $(,)? }) => {
        #[derive(Debug)]
        pub enum $name {
            $($(#[$doc])* $variant),*
        }
    };
}

rendered_enum!(Side {
    /// Rendered variant passed to the macro
    Left,
    Right,
});

macro_rules! plain_struct {
    ($name:ident) => {
        pub struct $name {
            /// Field of a generated struct that no source renders
            pub hidden: u32,
        }
    };
}

plain_struct!(Third);
